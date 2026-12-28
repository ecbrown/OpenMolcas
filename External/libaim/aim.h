/*
MIT License

Copyright (C) 2026 Eric C. Brown

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/

/*
 * aim.h — Umbrella Public ISO C17 / C++17 Header for the AIM Library
 *
 * Authoritative conventions: see CONVENTIONS.md (schema: aim.conventions.v1 / AIM-WFX-3.0)
 *   - Units: Gaussian Hartree atomic units (hbar = m_e = |e| = 4*pi*eps_0 = 1)
 *   - Principles: (1) Maximal symmetry projection + explicit C1 mode + full-orbit unfolding;
 *                 (2) Analytic derivatives & McMurchie-Davidson integrals over FD/quadrature;
 *                 (3) Pure side-effect-free functions; (4) Bit-deterministic parallelism;
 *                 (5) Unforced physical honesty; (6) Scale-relative conditioning;
 *                 (7) Exact telescopic L_chem -> L_BO limit recovery.
 *   - Harmonics: Spherical Harmonics (is_cartesian = 0: 1s, 3p, 5d, 7f, 9g, 11h, 13i) by default;
 *                Cartesian GTOs (is_cartesian = 1: Keith types 1..84, s..i) for completeness & WFX.
 *   - Linear Algebra: 3-tier fallback (System BLAS/LAPACK -> optional FetchContent LAPACK ->
 *                     built-in pure-C17 mathlib under AIM_FORCE_INTERNAL_MATHLIB).
 *   - Portability: C17 (-std=c17 -Werror=vla) and C++17; zero VLAs, zero _Complex,
 *                  zero <threads.h>, zero mutable global state.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */


#ifndef AIM_H
#define AIM_H

/* include/aim/constants.h */
/*
 * aim/constants.h -- the one definition of every physical constant aim uses
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * Source of the numbers: the 2022 CODATA adjustment,
 *   P. J. Mohr, D. B. Newell, B. N. Taylor, E. Tiesinga, "CODATA recommended values of the fundamental physical
 *   constants: 2022", Rev. Mod. Phys. 97, 025002 (2025), doi:10.1103/RevModPhys.97.025002, arXiv:2409.03787;
 *   digits as listed at https://physics.nist.gov/cuu/Constants/ (the 2022 table). The standard uncertainty, in
 *   the unit of the quantity, is in AIM_CONSTANTS_TABLE at the end of this file.
 *
 * Rules (CONVENTIONS.md Section 3.1):
 *   - A physical constant is defined here and nowhere else. Source files, tools, tests and the manual generator
 *     use these macros; a second copy of a value is a defect (test c_constants scans for them).
 *   - A quantity that a file or a state declares for itself (the speed of light in a wavefunction file, the
 *     masses of a multicomponent state) is read from that state. The values below are aim's own defaults for a
 *     state that declares nothing, and the values of aim's own calculations.
 *   - A published CODATA quantity is copied digit for digit from the table. A conversion that CODATA does not
 *     list is an exact expression of the quantities above it.
 *   - Atomic units are Gaussian Hartree units unless the name carries a unit (_M, _J, _HZ, _FM, ...).
 */

#ifndef AIM_CONSTANTS_H
#define AIM_CONSTANTS_H

/* Stringization of a macro value (default-value text that must follow the number) */
#define AIM_STRINGIFY_(x) #x
#define AIM_STRINGIFY(x)  AIM_STRINGIFY_(x)

/* The CODATA adjustment that the values below come from */
#define AIM_CODATA_EDITION        2022

/* SI defining constants and definitions (exact) */
#define AIM_SI_C_MPS              299792458.0             /* speed of light in vacuum, m/s */
#define AIM_SI_H_JS               6.62607015e-34          /* Planck constant, J s */
#define AIM_SI_E_C                1.602176634e-19         /* elementary charge, C */
#define AIM_SI_KB_JK              1.380649e-23            /* Boltzmann constant, J/K */
#define AIM_SI_NA_PER_MOL         6.02214076e23           /* Avogadro constant, 1/mol */
#define AIM_CAL_J                 4.184                   /* thermochemical calorie, J */

/* Fine-structure constant and speed of light in atomic units */
#define AIM_ALPHA_INV             137.035999177           /* 1 / alpha */
#define AIM_C_AU                  AIM_ALPHA_INV           /* c in atomic units */
#define AIM_LAMBDA_COMPTON_AU     (1.0 / AIM_C_AU)        /* alpha * a_0 = 1 / c */

/* Atomic units of length, energy, mass and time in SI */
#define AIM_A0_M                  5.29177210544e-11       /* Bohr radius, m */
#define AIM_EH_J                  4.3597447222060e-18     /* Hartree energy, J */
#define AIM_ME_KG                 9.1093837139e-31        /* electron mass, kg */
#define AIM_AU_TIME_S             2.4188843265864e-17     /* hbar / E_h, s */
#define AIM_AU_DIPOLE_CM          8.4783536198e-30        /* e a_0, C m */
#define AIM_AU_BFIELD_T           2.35051757077e5         /* hbar / (e a_0^2), T */

/* Particle masses in electron masses (nuclear masses are bare-nucleus masses) */
#define AIM_M_PROTON_AU           1836.152673426
#define AIM_M_DEUTERON_AU         3670.482967655
#define AIM_M_TRITON_AU           5496.92153551
#define AIM_M_HELION_AU           5495.88527984
#define AIM_M_ALPHA_AU            7294.29954171
#define AIM_U_M_PROTON_AU         3.2e-8
#define AIM_U_M_DEUTERON_AU       6.3e-8
#define AIM_U_M_TRITON_AU         2.1e-7
#define AIM_U_M_HELION_AU         1.6e-7
#define AIM_U_M_ALPHA_AU          1.7e-7
#define AIM_M_MUON_AU             206.7682827
#define AIM_ME_U                  5.485799090441e-4       /* electron mass in atomic mass units */
#define AIM_U_ME_U                9.7e-15                /* standard uncertainty of electron mass in u */
#define AIM_AMU_AU                (1.0 / AIM_ME_U)        /* atomic mass unit in electron masses */

/* g-factors; the electron value is the magnitude |g_e| (CODATA lists it negative) */
#define AIM_G_ELECTRON            2.00231930436092
#define AIM_G_PROTON              5.5856946893
#define AIM_G_DEUTERON            0.8574382335
#define AIM_G_TRITON              5.957924930
#define AIM_G_HELION              (-4.2552506995)

/* Magnetons */
#define AIM_MU_B_JT               9.2740100657e-24        /* Bohr magneton, J/T */
#define AIM_MU_N_JT               5.0507837393e-27        /* nuclear magneton, J/T */
#define AIM_MU_N_OVER_H_MHZ_T     7.6225932188            /* nuclear magneton / h, MHz/T */

/* Root-mean-square nuclear charge radii, fm */
#define AIM_R_PROTON_FM           0.84075
#define AIM_R_DEUTERON_FM         2.12778

/* Hartree energy in other units */
#define AIM_HARTREE_TO_EV         27.211386245981
#define AIM_HARTREE_TO_HZ         6.5796839204999e15
#define AIM_HARTREE_TO_MHZ        (AIM_HARTREE_TO_HZ * 1.0e-6)
#define AIM_HARTREE_TO_KHZ        (AIM_HARTREE_TO_HZ * 1.0e-3)
#define AIM_HARTREE_TO_PER_M      2.1947463136314e7       /* Hartree energy / (h c), 1/m */
#define AIM_HARTREE_TO_CM1        (AIM_HARTREE_TO_PER_M * 1.0e-2)
#define AIM_HARTREE_TO_K          3.1577502480398e5       /* Hartree energy / k_B, K */
#define AIM_HARTREE_TO_KJMOL      (AIM_EH_J * AIM_SI_NA_PER_MOL * 1.0e-3)
#define AIM_HARTREE_TO_KCALMOL    (AIM_HARTREE_TO_KJMOL / AIM_CAL_J)
#define AIM_RYDBERG_HZ            3.2898419602500e15      /* Rydberg constant times c, Hz */
#define AIM_CM1_TO_MHZ            29979.2458              /* c in cm/us (exact) */

/* Atomic unit of time, dipole moment */
#define AIM_FS_PER_AU             (AIM_AU_TIME_S * 1.0e15)
#define AIM_DEBYE_CM              (1.0e-21 / AIM_SI_C_MPS) /* debye, C m (exact) */
#define AIM_DEBYE_PER_AU          (AIM_AU_DIPOLE_CM / AIM_DEBYE_CM)

/* Length conversions */
#define AIM_BOHR_TO_ANGSTROM      (AIM_A0_M * 1.0e10)
#define AIM_ANGSTROM_TO_BOHR      (1.0 / AIM_BOHR_TO_ANGSTROM)
#define AIM_FM_TO_BOHR            (1.0e-15 / AIM_A0_M)
#define AIM_R_PROTON_BOHR         (AIM_R_PROTON_FM * AIM_FM_TO_BOHR)
#define AIM_R_DEUTERON_BOHR       (AIM_R_DEUTERON_FM * AIM_FM_TO_BOHR)

/*
 * The table of record: X(macro, symbol, unit, kind, standard uncertainty in that unit).
 * kind 0: exact (SI definition); kind 1: adjusted CODATA quantity; kind 2: derived (an exact expression of
 * rows above it; no independent uncertainty, listed as 0). A consumer expands the macro name through its own X,
 * for example { #m, (double)(m), symbol, unit, kind, u }; the manual generator and test c_constants do.
 * The table is written as two macros, joined at the end, only so that no logical source line is longer than the 4095
 * characters that ISO C17 (5.2.4.1) guarantees every implementation.
 */
#define AIM_CONSTANTS_TABLE_1(X)                                                                            \
    X(AIM_SI_C_MPS,           "c",                              "m s^-1",        0, 0.0)                    \
    X(AIM_SI_H_JS,            "h",                              "J s",           0, 0.0)                    \
    X(AIM_SI_E_C,             "e",                              "C",             0, 0.0)                    \
    X(AIM_SI_KB_JK,           "k_B",                            "J K^-1",        0, 0.0)                    \
    X(AIM_SI_NA_PER_MOL,      "N_A",                            "mol^-1",        0, 0.0)                    \
    X(AIM_CAL_J,              "thermochemical calorie",         "J",             0, 0.0)                    \
    X(AIM_ALPHA_INV,          "1/alpha = c in atomic units",    "1",             1, 2.1e-8)                 \
    X(AIM_A0_M,               "a_0",                            "m",             1, 8.2e-21)                \
    X(AIM_EH_J,               "E_h",                            "J",             1, 4.8e-30)                \
    X(AIM_ME_KG,              "m_e",                            "kg",            1, 2.8e-40)                \
    X(AIM_AU_TIME_S,          "hbar/E_h",                       "s",             1, 2.6e-29)                \
    X(AIM_AU_DIPOLE_CM,       "e a_0",                          "C m",           1, 1.3e-39)                \
    X(AIM_AU_BFIELD_T,        "hbar/(e a_0^2)",                 "T",             1, 7.3e-5)                 \
    X(AIM_M_PROTON_AU,        "m_p/m_e",                        "1",             1, AIM_U_M_PROTON_AU)       \
    X(AIM_M_DEUTERON_AU,      "m_d/m_e",                        "1",             1, AIM_U_M_DEUTERON_AU)     \
    X(AIM_M_TRITON_AU,        "m_t/m_e",                        "1",             1, AIM_U_M_TRITON_AU)       \
    X(AIM_M_HELION_AU,        "m_h/m_e (helion)",               "1",             1, AIM_U_M_HELION_AU)        \
    X(AIM_M_ALPHA_AU,         "m_alpha/m_e",                    "1",             1, AIM_U_M_ALPHA_AU)         \
    X(AIM_M_MUON_AU,          "m_mu/m_e",                       "1",             1, 4.6e-6)                 \
    X(AIM_ME_U,               "m_e in u",                       "u",             1, AIM_U_ME_U)              \
    X(AIM_AMU_AU,             "u/m_e",                          "1",             2, 0.0)                    \
    X(AIM_G_ELECTRON,         "g_e, magnitude",                 "1",             1, 3.6e-13)                \
    X(AIM_G_PROTON,           "g_p",                            "1",             1, 1.6e-9)                 \
    X(AIM_G_DEUTERON,         "g_d",                            "1",             1, 2.2e-9)                 \
    X(AIM_G_TRITON,           "g_t",                            "1",             1, 1.2e-8)                 \
    X(AIM_G_HELION,           "g_h (3He nucleus)",              "1",             1, 3.4e-9)                 \
    X(AIM_MU_B_JT,            "mu_B",                           "J T^-1",        1, 2.9e-33)                \
    X(AIM_MU_N_JT,            "mu_N",                           "J T^-1",        1, 1.6e-36)                \
    X(AIM_MU_N_OVER_H_MHZ_T,  "mu_N/h",                         "MHz T^-1",      1, 2.4e-9)                 \
    X(AIM_R_PROTON_FM,        "r_p (rms charge radius)",        "fm",            1, 6.4e-4)                 \
    X(AIM_R_DEUTERON_FM,      "r_d (rms charge radius)",        "fm",            1, 2.7e-4)
#define AIM_CONSTANTS_TABLE_2(X)                                                                            \
    X(AIM_HARTREE_TO_EV,      "E_h in eV",                      "eV",            1, 3.0e-11)                \
    X(AIM_HARTREE_TO_HZ,      "E_h/h",                          "Hz",            1, 7.2e3)                  \
    X(AIM_HARTREE_TO_MHZ,     "E_h/h",                          "MHz",           2, 0.0)                    \
    X(AIM_HARTREE_TO_KHZ,     "E_h/h",                          "kHz",           2, 0.0)                    \
    X(AIM_HARTREE_TO_PER_M,   "E_h/(h c)",                      "m^-1",          1, 2.4e-5)                 \
    X(AIM_HARTREE_TO_CM1,     "E_h/(h c)",                      "cm^-1",         2, 0.0)                    \
    X(AIM_HARTREE_TO_K,       "E_h/k_B",                        "K",             1, 3.4e-7)                 \
    X(AIM_HARTREE_TO_KJMOL,   "E_h N_A",                        "kJ mol^-1",     2, 0.0)                    \
    X(AIM_HARTREE_TO_KCALMOL, "E_h N_A / calorie",              "kcal mol^-1",   2, 0.0)                    \
    X(AIM_RYDBERG_HZ,         "R_inf c",                        "Hz",            1, 3.6e3)                  \
    X(AIM_CM1_TO_MHZ,         "c",                              "MHz per cm^-1", 0, 0.0)                    \
    X(AIM_FS_PER_AU,          "atomic unit of time",            "fs",            2, 0.0)                    \
    X(AIM_DEBYE_CM,           "debye",                          "C m",           0, 0.0)                    \
    X(AIM_DEBYE_PER_AU,       "e a_0 in debye",                 "D",             2, 0.0)                    \
    X(AIM_BOHR_TO_ANGSTROM,   "a_0 in angstrom",                "angstrom",      2, 0.0)                    \
    X(AIM_ANGSTROM_TO_BOHR,   "angstrom in a_0",                "bohr",          2, 0.0)                    \
    X(AIM_FM_TO_BOHR,         "fm in a_0",                      "bohr",          2, 0.0)                    \
    X(AIM_R_PROTON_BOHR,      "r_p",                            "bohr",          2, 0.0)                    \
    X(AIM_R_DEUTERON_BOHR,    "r_d",                            "bohr",          2, 0.0)
#define AIM_CONSTANTS_TABLE(X) AIM_CONSTANTS_TABLE_1(X) AIM_CONSTANTS_TABLE_2(X)

#endif /* AIM_CONSTANTS_H */

/* include/aim/export.h */
/*
 * aim/export.h — Visibility macros, versions, enums & status codes
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_EXPORT_H
#define AIM_EXPORT_H

/* Floating-point model. aim needs IEEE 754 arithmetic evaluated as the source states it: its isfinite() guards, the NaN
 * that marks a value that was not computed, its error bounds and the identity of bits between derivative orders do not
 * survive a fast-math model, which may assume that no NaN or infinity occurs, reorder sums and flush subnormals
 * (CONVENTIONS.md Section 1.5). A translation unit that includes this header, as the hosted aim.h and aim.c do, is
 * refused under -ffast-math, -Ofast and -ffinite-math-only (GCC, clang, clang-cl, icx: __FAST_MATH__, and
 * __FINITE_MATH_ONLY__ when it is 1) and under /fp:fast (MSVC, clang-cl and icx: _M_FP_FAST).
 * icx is refused in its default model, which is fast: it defines __NO_MATH_ERRNO__ (Linux and Windows) and, on Windows,
 * _M_FP_FAST, which none of its models -fp-model=precise, strict and consistent (/fp:precise, /fp:strict) defines. Build
 * with /fp:precise on Windows or -fp-model=precise on Linux; the CMake build passes it to every target. Options that
 * define no macro (-funsafe-math-optimizations, -fassociative-math, -ffp-model=fast) are rejected by the CMake build and
 * are not allowed in a host's build of aim.c either; so is contraction across statements: compile with -ffp-contract=off
 * (the sources also ask for it with #pragma STDC FP_CONTRACT OFF, #pragma GCC optimize and #pragma fp_contract(off),
 * which an explicit -ffp-contract=fast overrides). The macros of each compiler and mode are in
 * tests/data/fp_model_table.txt. */
#if defined(__INTEL_LLVM_COMPILER) && (defined(__NO_MATH_ERRNO__) || defined(_M_FP_FAST))
#  error "aim requires IEEE floating point: icx's default floating-point model is fast. Build with /fp:precise on Windows or -fp-model=precise on Linux (CONVENTIONS.md Section 1.5)"
#elif (defined(__FAST_MATH__) && (__FAST_MATH__ + 0)) || (defined(__FINITE_MATH_ONLY__) && (__FINITE_MATH_ONLY__ + 0)) || \
    defined(_M_FP_FAST)
#  error "aim requires IEEE floating point: do not compile with -ffast-math, -Ofast, -ffinite-math-only, -fp-model=fast or /fp:fast (CONVENTIONS.md Section 1.5)"
#endif

#include <stddef.h>
#include <stdint.h>


#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32) && defined(AIM_BUILD_SHARED)
#  define AIM_API __declspec(dllexport)
#elif defined(_WIN32) && defined(AIM_USE_SHARED)
#  define AIM_API __declspec(dllimport)
#elif defined(__GNUC__) || defined(__clang__)
#  define AIM_API __attribute__((visibility("default")))
#else
#  define AIM_API
#endif

/* Version (mirrors CONVENTIONS.md aim.conventions.v1). The macros are plain integer and string literals, so a host
 * bridge can test them at compile time in the preprocessor (#if) and in static_assert / _Static_assert, in the modular
 * headers (include/aim.h) and in the hosted bundle (hosted/aim.h) alike:
 *   AIM_VERSION_MAJOR, _MINOR, _PATCH   the release; 0.0.2 is the core release
 *   AIM_VERSION_TWEAK                   0 for a release, n for a patch release 0.0.2.n
 *   AIM_VERSION_NUMBER                  1000000 * MAJOR + 10000 * MINOR + 100 * PATCH + TWEAK, each part below 100:
 *                                       0.0.2 is 200, 0.0.2.1 is 201, 0.1.0 is 10000, 1.0.0 is 1000000
 *   AIM_VERSION_ENCODE(ma, mi, pa, tw)  the same encoding of four parts
 *   AIM_VERSION_AT_LEAST(ma, mi, pa)    1 when this header is of release ma.mi.pa or later, else 0
 *   AIM_VERSION_STRING                  "0.0.2", or "0.0.2.1" when TWEAK is not 0: the one formatter of the version, which
 *                                       aim_version_string() returns and every place that prints the version prints
 * At run time aim_version() returns the AIM_VERSION_NUMBER the library was built with (aim_version_string(), and
 * aim_version_major/minor/patch/tweak(), the parts): a bridge linked to a shared library compares it with the
 * AIM_VERSION_NUMBER of the header it was compiled against. */
#define AIM_VERSION_MAJOR 1
#define AIM_VERSION_MINOR 2
#define AIM_VERSION_PATCH 0
#define AIM_VERSION_TWEAK 0
#define AIM_VERSION_ENCODE(major, minor, patch, tweak) \
    ((major) * 1000000 + (minor) * 10000 + (patch) * 100 + (tweak))
#define AIM_VERSION_NUMBER \
    AIM_VERSION_ENCODE(AIM_VERSION_MAJOR, AIM_VERSION_MINOR, AIM_VERSION_PATCH, AIM_VERSION_TWEAK)
#define AIM_VERSION_AT_LEAST(major, minor, patch) \
    (AIM_VERSION_NUMBER >= AIM_VERSION_ENCODE(major, minor, patch, 0))
#define AIM_VERSION_STRING_PART_(x) #x
#define AIM_VERSION_STRING_PART(x) AIM_VERSION_STRING_PART_(x)
#if AIM_VERSION_TWEAK > 0
#  define AIM_VERSION_STRING                                                                   \
      AIM_VERSION_STRING_PART(AIM_VERSION_MAJOR) "." AIM_VERSION_STRING_PART(AIM_VERSION_MINOR) \
      "." AIM_VERSION_STRING_PART(AIM_VERSION_PATCH) "." AIM_VERSION_STRING_PART(AIM_VERSION_TWEAK)
#else
#  define AIM_VERSION_STRING                                                                   \
      AIM_VERSION_STRING_PART(AIM_VERSION_MAJOR) "." AIM_VERSION_STRING_PART(AIM_VERSION_MINOR) \
      "." AIM_VERSION_STRING_PART(AIM_VERSION_PATCH)
#endif

/* Default integer width model: ILP64 (64-bit) by default, with explicit LP64 hosted compatibility. */
#if defined(AIM_HOSTED_LP64) && !defined(AIM_INT_MODEL_ILP64)
#  define AIM_DEFAULT_INT_BITS 32
typedef int32_t aim_host_int;
#else
#  define AIM_DEFAULT_INT_BITS 64
typedef int64_t aim_host_int;
#endif

/* Automatic symmetry-preserving Gamma-centered k-point selector sentinel */
#define AIM_KGRID_AUTO 0

/* Numerical factors (the physical constants, AIM_C_AU among them, are in aim/constants.h) */
#define AIM_POISSON_RHS_FACTOR    12.56637061435917295385 /* 4 * pi */
#define AIM_MAXWELL_ENERGY_DIV    25.13274122871834590770 /* 8 * pi */
#define AIM_KATO_SLOPE_PER_Z      (-2.0)
#define AIM_MAX_ANGULAR_MOMENTUM  16                      /* s..q (up to l = 16 dynamically) */
#define AIM_KEITH_MAX_WFX_TYPE    84

/* Jets of the basis functions (aim_eval_ao_jet, Section 5): the highest derivative order, the number of components
 * of a jet to order d, and the component of d^lx/dx^lx d^ly/dy^ly d^lz/dz^lz. Arguments are evaluated more than
 * once. */
#define AIM_AO_JET_STACK_ORDER    6
#define AIM_AO_JET_MAX_ORDER      64
#define AIM_AO_JET_NCOMP(d)       (((d) + 1) * ((d) + 2) * ((d) + 3) / 6)
#define AIM_AO_JET_INDEX(lx, ly, lz)                                                                   \
    (((lx) + (ly) + (lz)) * ((lx) + (ly) + (lz) + 1) * ((lx) + (ly) + (lz) + 2) / 6 +                   \
     ((ly) + (lz)) * ((ly) + (lz) + 1) / 2 + (lz))

/* The precision judgment of aim_eval_density_jet (CONVENTIONS.md Section 4.6): the length an order that vanishes as a
 * whole is judged over, and the bound below which no derivative is imprecise */
#define AIM_DENSITY_JET_LENGTH    1e-3                    /* bohr */
#define AIM_DENSITY_JET_FLOOR     1e-250

/* Execution backends (CONVENTIONS.md Section 1) */
enum aim_exec_backend {
    AIM_EXEC_SERIAL   = 0,
    AIM_EXEC_OPENMP   = 1,
    AIM_EXEC_OSTHREAD = 2,
    AIM_EXEC_CUSTOM   = 3,
    AIM_EXEC_GCD      = 4 /* Apple Grand Central Dispatch; falls back to OS threads elsewhere */
};

/* Symmetry modes (CONVENTIONS.md Principle 1: Do not compute what you can project). The legacy atom-grid
 * aim_integrate_basins_sym path projects orbit representatives of the atoms. aim_integrate_density_basins_flow_sym
 * takes its group from the symmetry state of the run (one certificate of the density, with the residual of every
 * operation and a tolerance derived from the convergence the state declares; sym.mode / --symmetry auto|report|off,
 * --c1 being off) and uses the largest subgroup under which its attractors form complete orbits; a representative
 * integrates the wedge of its stabilizer (a fundamental domain of its rotations, mirror planes, inversion and
 * rotoreflections, in any orientation of the molecule). Crystals keep the octant rule
 * only where the cubic group passes the tests of aim_crystal_integrate_cell_flat. */
enum aim_sym_mode {
    AIM_SYM_C1      = 0, /* Explicit "dumb way" C1 reference evaluation */
    AIM_SYM_MAXIMAL = 1  /* Exact supported projection for the selected calculation path */
};

/* Three-tier linear algebra active backend (CONVENTIONS.md Section 1.5) */
enum aim_linalg_backend {
    AIM_LINALG_INTERNAL = 0, /* Built-in pure-C17 mathlib */
    AIM_LINALG_FETCH    = 1, /* CMake FetchContent Reference-LAPACK */
    AIM_LINALG_SYSTEM   = 2  /* System BLAS / LAPACK */
};

/* Wavefunction file formats (CONVENTIONS.md Section 4) */
enum aim_wfn_format {
    AIM_FMT_UNKNOWN     = 0,
    AIM_FMT_WFN_CLASSIC = 1,
    AIM_FMT_WIDE_WFN    = 2,
    AIM_FMT_WFX_1_0     = 3,
    AIM_FMT_PGA_WFX_2_0 = 4,
    AIM_FMT_WFX_3_0 = 5,
    AIM_FMT_H5       = 6,
    AIM_FMT_JSON     = 7,
    AIM_FMT_MOLDEN   = 8  /* a Molden file (CONVENTIONS.md, "Molden Import and Its Convention Guard") */
};

/* Status codes */
enum aim_status {
    AIM_OK            =  0,
    AIM_ERR_ARG       = -1,
    AIM_ERR_NOMEM     = -2,
    AIM_ERR_RANGE     = -3,
    AIM_ERR_IO        = -4,
    AIM_ERR_PARSE     = -5,
    AIM_ERR_CONVERGE  = -6,
    AIM_ERR_UNSUPPORTED = -8, /* the data cannot be represented, or do not determine the requested quantity */
    AIM_ERR_PRECISION = -9,   /* a derivative may have lost more than half its digits, by its rounding bound
                                   (aim_eval_density_jet); every output is written */
    AIM_ERR_LEGACY_WALLED = -10 /* walled-off legacy literature mode was not explicitly enabled or compiled */
};

/* Critical-point signatures (3, s) */
enum aim_cp_type {
    AIM_CP_DEGENERATE = 0,
    AIM_CP_ATTRACTOR  = 1, /* (3, -3) */
    AIM_CP_BOND       = 2, /* (3, -1) */
    AIM_CP_RING       = 3, /* (3, +1) */
    AIM_CP_CAGE       = 4  /* (3, +3) */
};

/* The detail of the last failure of a parser or converter on this thread: a sentence naming what was refused (the
 * section, the line and the reason), "" when the call that set it succeeded. Read it right after a call that returned a
 * failure; it is replaced by the next call that sets it. A refused or flagged call that is not a parser says it too: the orbital
 * gradient that a GASSCF stopped at, the shell that a native SCF left split between occupied and virtual orbitals. The string
 * belongs to the library and is valid until the next call on the thread. */
AIM_API const char *aim_last_error_detail(void);

#ifdef __cplusplus
}
#endif

#endif /* AIM_EXPORT_H */

/* include/aim/types.h */
/*
 * aim/types.h — Fundamental integer, handle, callback, CP & basin result types
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_TYPES_H
#define AIM_TYPES_H


#ifdef __cplusplus
extern "C" {
#endif

typedef int64_t aim_int;

/* Optional caller-provided parallel executor hook for host QC packages. The library calls a custom executor
 * (aim_ctx_set_custom_executor) from the thread that called it, as exec_fn(n_items, n_threads, body, arg, user_pool),
 * with n_items >= 2 and 2 <= n_threads <= n_items. The executor calls body(begin, end, tid, arg) for ranges that are
 * disjoint, lie within [0, n_items) and together cover every item once, on as many threads as it likes, and returns
 * after every call of body has returned. The kernels write the result of an item only in the call whose range holds it
 * and do not use tid; the library does not check the ranges. */
typedef void (*aim_range_fn)(aim_int begin, aim_int end, int32_t tid, void *arg);
typedef void (*aim_executor_fn)(aim_int n_items, int32_t n_threads, aim_range_fn body, void *arg, void *user_pool);

/* Opaque reentrant handles */
typedef struct aim_ctx     aim_ctx;
typedef struct aim_wfn     aim_wfn;
typedef struct aim_crystal aim_crystal;
typedef struct aim_wfx_4c_density aim_wfx_4c_density;
typedef struct aim_native_mra_density aim_native_mra_density;
typedef struct aim_multipole_approx_density aim_multipole_approx_density;
typedef struct aim_gaussian_df aim_gaussian_df;

/* Critical-point record. local_test_passed is a contraction test sampled at 27 points of a small box: it is not an
 * interval enclosure and not a proof of existence, uniqueness or completeness. */
typedef struct aim_cp {
    double  xyz[3];
    double  rho;
    double  grad_norm;
    double  hess_eig[3];      /* ascending: eig[0] <= eig[1] <= eig[2] */
    double  laplacian;
    double  krawczyk_radius;  /* estimated image radius when the sampled test passed, else -1; not its box halfwidth */
    int32_t rank;
    int32_t signature;        /* n_pos - n_neg in {-3, -1, +1, +3} */
    int32_t type;             /* enum aim_cp_type */
    int32_t local_test_passed; /* 1 if the iteration converged and the sampled test passed; not a proof */
} aim_cp;

/* Per-atom basin & 3D punctured-Maxwell BIE result (honest unforced values) */
typedef struct aim_atom_result {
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
    double  reserved_energy;  /* reserved for binary compatibility */
    double  V_BIE;            /* local 3D punctured-Maxwell potential energy; NaN unless BIE was requested */
    double  E_BIE;            /* G(Omega_A) + V_BIE(Omega_A); NaN unless BIE was requested */
    double  dV_surf;          /* interatomic Maxwell surface flux across partial Omega_A */
    double  lambda_loc;       /* AOM/2-RDM localization index lambda(A); NaN when unavailable; AIM_AOM_STATUS (observables.h) */
    /* CONVENTIONS.md K3: a basin contains exactly one attractor, and a nucleus belongs to the basin that contains
     * it. A nucleus whose density has no maximum of its own lies inside the basin of another attractor, which is then a
     * multi-nuclear basin. Its row keeps the nucleus (atom_index) but is not a basin: it has no population, kinetic
     * integrals or energy, and no charge, its nuclear terms and its charge being those of the basin that holds it.
     *   0       this row is a basin (or a non-nuclear attractor);
     *   h > 0   this row is a nucleus inside the basin of row h - 1 (0-based), and nothing else;
     *   h < 0   this row is a nucleus that no basin could be shown to contain, as one on a zero-flux surface: it is
     *           reported, not assigned, and keeps its own nuclear terms so that the energy still closes. */
    int32_t host_basin;
} aim_atom_result;

#ifdef __cplusplus
}
#endif

#endif /* AIM_TYPES_H */

/* include/aim/ctx.h */
/*
 * aim/ctx.h — Context lifecycle, Three-Tier linear algebra & Boys batch evaluator
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_CTX_H
#define AIM_CTX_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 1. Version, Conventions Metadata, & Reentrant Context Lifecycle
 * ------------------------------------------------------------------------- */
AIM_API int32_t aim_version_major(void);
AIM_API int32_t aim_version_minor(void);
AIM_API int32_t aim_version_patch(void);
AIM_API int32_t aim_version_tweak(void);
/* AIM_VERSION_NUMBER (export.h) of the library that is running: a bridge compares it with the AIM_VERSION_NUMBER of the
 * header it was compiled against. aim_version_string() is its AIM_VERSION_STRING, "0.0.2" or "0.0.2.1", a static string. */
AIM_API int32_t aim_version(void);
AIM_API const char *aim_version_string(void);
AIM_API int32_t aim_has_openmp(void);
AIM_API int32_t aim_has_legacy_literature(void);
AIM_API int32_t aim_available_cpus(void);
AIM_API int32_t aim_linalg_tier(void);
/* Reports the active provider's integer width in bits: 0 = internal pure-C17 mathlib,
 * 32 = LP64, 64 = ILP64, or negative (-32/-64) when a forced generic-provider width
 * disagrees with its runtime probe (falling back safely to internal pure-C17 mathlib).
 * Accelerate reports the width of its selected typed header interface. */
AIM_API int32_t aim_linalg_int_bits(void);
/* Returns host C17 data model string: "ILP32", "LLP64", "LP64", or "ILP64". */
AIM_API const char *aim_data_model_name(void);
/* Returns default AIM build integer width in bits: 64 (ILP64 default) or 32 (LP64 hosted compatibility). */
AIM_API int32_t aim_default_int_bits(void);
AIM_API int32_t aim_shell_ncomp(int32_t l, int32_t is_cartesian);

/* Canonical Keith 1..84 (s..i) <-> (lx, ly, lz) mapping (CONVENTIONS.md Section 4.2) */
AIM_API int32_t aim_keith_type_to_lxyz(int32_t keith_type, int32_t *lxyz_out3);
AIM_API int32_t aim_lxyz_to_keith_type(int32_t lx, int32_t ly, int32_t lz);

/* n_threads <= 0 uses every processor the system reports (4 where it reports none); n_threads == 1 runs serially.
 * AIM_EXEC_GCD uses Grand Central Dispatch on Apple and falls back to OS threads elsewhere. */
AIM_API aim_ctx *aim_ctx_create(int32_t backend, int32_t n_threads);
AIM_API int32_t    aim_ctx_set_custom_executor(aim_ctx *ctx, aim_executor_fn exec_fn, void *user_pool);
AIM_API int32_t    aim_ctx_backend(const aim_ctx *ctx);
AIM_API int32_t    aim_ctx_num_threads(const aim_ctx *ctx);
AIM_API void       aim_ctx_destroy(aim_ctx *ctx);

/* Reentrant progress observation (silent by default when unset; invoked on the coordinating thread only). */
typedef struct aim_progress_event {
    const char *phase;       /* e.g. "topology", "approx", "paths", "graph", "basins", "bie", "integrals" */
    const char *detail;      /* nullable human-readable status note */
    int32_t     phase_index; /* 1-based phase index when inside a multi-phase driver, or 0 */
    int32_t     phase_count; /* total phases in driver, or 0 */
    int32_t     step_done;   /* completed sub-units inside current phase */
    int32_t     step_total;  /* total sub-units inside current phase */
    double      fraction;    /* phase completion fraction in [0.0, 1.0] */
} aim_progress_event;

typedef void (*aim_progress_fn)(const aim_progress_event *ev, void *user_data);

AIM_API int32_t aim_ctx_set_progress(aim_ctx *ctx, aim_progress_fn fn, void *user_data);

/* Three evaluation modes shared across topology, basin/BIE integration, scene & CLI drivers:
 *   AIM_DF_MODE_POLISH (0): opt-in DF-guided mode (--df polish, or implicit when --df-* fit options
 *                           are supplied); seeds CPs and guides IAS/flow/cubature from Gaussian DF
 *                           while polishing every CP (Newton), every IAS/Zero-ODE boundary (exact
 *                           grad rho), and volume integrals to canonical exact tolerance.
 *   AIM_DF_MODE_EXACT  (1): default mode on fresh contexts; canonical exact wavefunction evaluation
 *                           on every path with zero Gaussian DF setup.
 *   AIM_DF_MODE_ONLY   (2): self-consistent C^infinity Gaussian DF ("cartoon world") with zero exact
 *                           fallback, tagged non-research (research_grade=0). */
enum aim_df_mode {
    AIM_DF_MODE_POLISH = 0,
    AIM_DF_MODE_EXACT  = 1,
    AIM_DF_MODE_ONLY   = 2
};

AIM_API int32_t aim_ctx_set_df_mode(
    aim_ctx *ctx,
    int32_t df_mode);

AIM_API int32_t aim_ctx_df_mode(
    const aim_ctx *ctx);

/* -------------------------------------------------------------------------
 * 2. Three-Tier Linear Algebra (System BLAS/LAPACK -> Fetch -> C17 Mathlib)
 * ------------------------------------------------------------------------- */
/* Row-major C[m x n] = alpha * op(A)[m x k] * op(B)[k x n] + beta * C[m x n] */
AIM_API int32_t aim_dgemm(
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

/* Grouped row-major GEMM. Each pointer array has batch_count entries and each
 * operation uses the same dimensions, transpose flags, alpha, and beta. Output
 * matrices must be disjoint. A vendor CBLAS batch routine is used when present;
 * otherwise this calls aim_dgemm for each item. */
AIM_API int32_t aim_dgemm_batch(
    int32_t trans_a,
    int32_t trans_b,
    int32_t m,
    int32_t n,
    int32_t k,
    int32_t batch_count,
    double alpha,
    const double *const *A_batch,
    const double *const *B_batch,
    double beta,
    double *const *C_batch);

/* Row-major y = alpha * op(A) * x + beta * y. trans_a is 0 for A*x and 1 for A^T*x. */
AIM_API int32_t aim_dgemv(
    int32_t trans_a,
    int32_t m,
    int32_t n,
    double alpha,
    const double *A,
    const double *x,
    double beta,
    double *y);

/* Split-complex row-major y = alpha * op(A) * x + beta * y. Transpose flags
 * match aim_zgemm: 0 (N), 1 (T), and 2 (conjugate transpose). */
AIM_API int32_t aim_zgemv(
    int32_t trans_a,
    int32_t m,
    int32_t n,
    double alpha,
    const double *A_re,
    const double *A_im,
    const double *x_re,
    const double *x_im,
    double beta,
    double *y_re,
    double *y_im);

/* Contiguous Level-1 vector operations. They dispatch to the selected BLAS
 * provider when its integer ABI is compatible, and use C17 loops otherwise. */
AIM_API int32_t aim_dcopy(int32_t n, const double *x, double *y);
AIM_API int32_t aim_dscal(int32_t n, double alpha, double *x);
AIM_API int32_t aim_daxpy(int32_t n, double alpha, const double *x, double *y);
AIM_API int32_t aim_ddot(int32_t n, const double *x, const double *y, double *dot_out);
AIM_API int32_t aim_dnrm2(int32_t n, const double *x, double *norm_out);

/* Row-major rank-1 update A[m x n] += alpha * x[m] * y[n]; lda >= n. */
AIM_API int32_t aim_dger(int32_t m, int32_t n, double alpha,
                         const double *x, const double *y, double *A, int32_t lda);

/* Split-complex row-major C = alpha * op(A) * op(B) + beta * C. Each real/imaginary
 * array is a dense matrix; transpose flags are 0 (N), 1 (T), and 2 (conjugate transpose). */
AIM_API int32_t aim_zgemm(
    int32_t trans_a,
    int32_t trans_b,
    int32_t m,
    int32_t n,
    int32_t k,
    double alpha,
    const double *A_re,
    const double *A_im,
    const double *B_re,
    const double *B_im,
    double beta,
    double *C_re,
    double *C_im);

/* Real symmetric eigensolver (ascending evals[n], row-major evecs[n*n] with V[:,j] = eigenvector j) */
AIM_API int32_t aim_dsyev(
    int32_t n,
    const double *A_sym,
    double *evals_out,
    double *evecs_out);

/* Zero-_Complex Hermitian eigensolver (H = A_re + i A_im, evals[n] ascending, U_re[n*n], U_im[n*n]),
 * preserving repeated and nearly degenerate eigenvalues. */
AIM_API int32_t aim_hermitian_eig(
    int32_t n,
    const double *A_re,
    const double *A_im,
    double *evals_out,
    double *U_re_out,
    double *U_im_out);

/* Zero-_Complex Quaternion Kramers Hermitian eigensolver (Q = Q0 + i Q1 + j Q2 + k Q3):
 * returns n Kramers-pair eigenvalues evals_out[n] and quaternion eigenvectors Q_vecs_out[4 * n * n]. */
AIM_API int32_t aim_quat_eig(
    int32_t n,
    const double *Q_blocks4, /* [4 * n * n]: Q0 (sym), Q1, Q2, Q3 (skew-sym) */
    double *evals_out,
    double *Q_vecs_out);

/* Cholesky SPD linear solver A * X = B (row-major A[n*n], B[n*nrhs], X_out[n*nrhs]) */
AIM_API int32_t aim_cholesky_solve(
    int32_t n,
    int32_t nrhs,
    const double *A_spd,
    const double *B_rhs,
    double *X_out);

/* Native 64-bit integer (ILP64 / INTEGER*8 / int64_t) Linear Algebra Entry Points.
 * GEMM uses compact row-major matrices and tiles/packs dimensions that exceed an LP64
 * provider's integer range. A and B must not overlap C. Full-matrix LAPACK problems
 * remain limited by the solver's integer width. */
AIM_API int32_t aim_dgemm_i64(
    int64_t trans_a,
    int64_t trans_b,
    int64_t m,
    int64_t n,
    int64_t k,
    double alpha,
    const double *A,
    const double *B,
    double beta,
    double *C);

AIM_API int32_t aim_dsyev_i64(
    int64_t n,
    const double *A_sym,
    double *evals_out,
    double *evecs_out);

AIM_API int32_t aim_hermitian_eig_i64(
    int64_t n,
    const double *A_re,
    const double *A_im,
    double *evals_out,
    double *U_re_out,
    double *U_im_out);

AIM_API int32_t aim_quat_eig_i64(
    int64_t n,
    const double *Q_blocks4,
    double *evals_out,
    double *Q_vecs_out);

AIM_API int32_t aim_cholesky_solve_i64(
    int64_t n,
    int64_t nrhs,
    const double *A_spd,
    const double *B_rhs,
    double *X_out);

/* -------------------------------------------------------------------------
 * 3. Boys Function, Wavefunctions, .wfn / Wide-WFN / AIM-WFX-3.0, & <EDF>
 * ------------------------------------------------------------------------- */
AIM_API int32_t aim_boys_batch(
    int32_t m_max,
    aim_int n_pts,
    const double *T_arr,
    double *F_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_CTX_H */

/* include/aim/params.h */
/*
 * aim/params.h — Unified C17 Parameter Registry, Validation & Runtime Context Overrides
 *
 * Exposes every adjustable numerical, basis, integration, surface, diagnostic,
 * observable, crystal, FCI, ETO, and precision-ion parameter with strict types,
 * physical bounds, units, defaults, and practical guidance.
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_PARAMS_H
#define AIM_PARAMS_H


#ifdef __cplusplus
extern "C" {
#endif

enum aim_param_type {
    AIM_PARAM_INT64 = 1,
    AIM_PARAM_REAL  = 2,
    AIM_PARAM_BOOL  = 3,
    AIM_PARAM_ENUM  = 4
};

enum aim_param_bound_flags {
    AIM_PARAM_MIN_CLOSED = 1 << 0,
    AIM_PARAM_MIN_OPEN   = 1 << 1,
    AIM_PARAM_MAX_CLOSED = 1 << 2,
    AIM_PARAM_MAX_OPEN   = 1 << 3,
    AIM_PARAM_ZERO_AUTO  = 1 << 4,
    AIM_PARAM_OFF_ZERO   = 1 << 5  /* REAL: the tokens "off" and "none" are accepted and mean 0 */
};

typedef struct aim_param_spec {
    const char *key;          /* canonical dotted identifier, e.g. "basin.max_radial_panels" */
    const char *cli_flag;     /* canonical CLI option, e.g. "--max-radial-panels" */
    const char *domain;       /* subsystem group, e.g. "basin", "df", "cp", "crystal", "fci" */
    int32_t     type;         /* enum aim_param_type */
    int32_t     bound_flags;  /* bitmask of enum aim_param_bound_flags */
    int64_t     default_i64;  /* default for INT64 / BOOL / ENUM */
    int64_t     min_i64;      /* inclusive nonzero min for INT64 / BOOL / ENUM */
    int64_t     max_i64;      /* inclusive max for INT64 / BOOL / ENUM */
    double      default_f64;  /* default for REAL */
    double      min_f64;      /* min bound for REAL */
    double      max_f64;      /* max bound for REAL */
    const char *default_str;  /* formatted default for CLI display & manual tables */
    const char *enum_choices; /* pipe-separated valid tokens for ENUM, else "" */
    const char *units;        /* physical units string */
    const char *summary;      /* concise description */
    const char *advice;       /* practical tuning guidance */
} aim_param_spec;

AIM_API int32_t aim_param_count(void);
AIM_API int32_t aim_param_get_spec(int32_t index, aim_param_spec *out);
AIM_API int32_t aim_param_find(const char *key_or_flag);

AIM_API int32_t aim_ctx_reset_params(aim_ctx *ctx);
AIM_API int32_t aim_ctx_param_is_set(const aim_ctx *ctx, int32_t index);

AIM_API int32_t aim_ctx_set_param_str(
    aim_ctx *ctx,
    const char *key_or_flag,
    const char *value_str,
    char *err_buf,
    int32_t err_cap);

AIM_API int32_t aim_ctx_set_param_i64(
    aim_ctx *ctx,
    const char *key_or_flag,
    int64_t value);

AIM_API int32_t aim_ctx_set_param_f64(
    aim_ctx *ctx,
    const char *key_or_flag,
    double value);

AIM_API int32_t aim_ctx_get_param_i64(
    const aim_ctx *ctx,
    const char *key_or_flag,
    int64_t *value_out);

AIM_API int32_t aim_ctx_get_param_f64(
    const aim_ctx *ctx,
    const char *key_or_flag,
    double *value_out);

AIM_API int32_t aim_ctx_get_param_str(
    const aim_ctx *ctx,
    const char *key_or_flag,
    char *buf,
    int32_t buf_cap);

#ifdef __cplusplus
}
#endif

#endif /* AIM_PARAMS_H */

/* include/aim/ks_dft.h */
/*
 * aim/ks_dft.h — Kohn-Sham exchange-correlation energy densities and the functional definition of a host
 *
 * Part of the libaim public API (umbrella header: aim.h).
 *
 * A Kohn-Sham state has no physical pair density, so its basin energies are those of a labelled model: the orbital
 * energies of a determinant (kinetic, nuclear attraction, Coulomb, nuclear repulsion), the exact exchange of that
 * determinant scaled by the host's exact-exchange coefficient, and the semilocal exchange-correlation energy
 * density of the host's functional, integrated over each basin (CONVENTIONS.md 4.11.14; HOST_SYNC_SPEC.md,
 * "Kohn-Sham exchange-correlation definition"). The numbers that name a functional are libxc functional numbers
 * (an identifier space only: no libxc code or library is used). Every energy density is evaluated from the
 * published formulas in ISO C17.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_KS_DFT_H
#define AIM_KS_DFT_H


#ifdef __cplusplus
extern "C" {
#endif

/* At most this many leaf functionals in one definition. */
#define AIM_KS_MAX_COMPONENTS 16

/* Leaf functionals that aim evaluates, under their libxc numbers. */
enum aim_ks_libxc_number {
    AIM_KS_LDA_X         = 1,   /* Slater exchange, spin-scaled */
    AIM_KS_LDA_C_VWN     = 7,   /* Vosko-Wilk-Nusair V: Ceperley-Alder parameters, spin-stiffness interpolation */
    AIM_KS_LDA_C_VWN_RPA = 8,   /* Vosko-Wilk-Nusair: RPA parameters, f(zeta) interpolation */
    AIM_KS_GGA_X_PBE     = 101, /* Perdew-Burke-Ernzerhof exchange */
    AIM_KS_GGA_X_B88     = 106, /* Becke 1988 exchange */
    AIM_KS_GGA_C_PBE     = 130, /* Perdew-Burke-Ernzerhof correlation */
    AIM_KS_GGA_C_LYP     = 131  /* Lee-Yang-Parr correlation */
};

/* The functional definition a host exports (`<AIM Exchange-Correlation Functional Definition>`, AIM-H5
 * `/system/xc_definition`). The semilocal energy is  E_xc^sl = sum_k c_k int rho eps_k d^3r  with eps_k the energy per
 * particle of the leaf functional number_k at (rho_alpha, rho_beta, sigma_aa, sigma_ab, sigma_bb); the exact-exchange
 * operator of the host is [alpha + beta erfc(omega r12)] / r12 (libxc convention). */
typedef struct aim_ks_xc_definition {
    int32_t version;                       /* 1 */
    int32_t noncollinear;                  /* SPIN_FORM: 0 collinear, 1 noncollinear (generalized or two-component) */
    int32_t exchange_in_two_electron;      /* 1: the host's two_electron term holds J and the exact exchange */
    int32_t n_components;                  /* 1 .. AIM_KS_MAX_COMPONENTS */
    double  exact_exchange[3];             /* alpha (long range), beta (short range minus alpha), omega */
    int32_t component_number[AIM_KS_MAX_COMPONENTS];       /* libxc number of the leaf, 0 for a host kernel without one */
    double  component_coefficient[AIM_KS_MAX_COMPONENTS];
    char    component_name[AIM_KS_MAX_COMPONENTS][48];
    char    name[96];                      /* the host's name for the functional (informational) */
    char    evaluator[96];                 /* what evaluated the energy density (provenance) */
    char    quadrature[192];               /* the host's numerical integration of the semilocal energy (optional) */
    char    unknown_keys[96];              /* keys of the record that aim does not know, comma separated; "" when none */
} aim_ks_xc_definition;

/* The name of a leaf functional that aim evaluates ("XC_GGA_X_B88"), NULL for a number it does not. */
AIM_API const char *aim_ks_component_name(int32_t libxc_number);

/* Energy per particle (hartree) of one leaf functional at the spin densities rho = {rho_alpha, rho_beta} (bohr^-3) and
 * the gradient invariants sigma = {|grad rho_a|^2, grad rho_a . grad rho_b, |grad rho_b|^2} (bohr^-8), with the input
 * thresholds of the libxc reference implementation (a point below a functional's density threshold gives 0).
 * AIM_ERR_UNSUPPORTED for a number that aim does not evaluate, AIM_ERR_ARG for a negative or non-finite input. */
AIM_API int32_t aim_ks_component_eps(int32_t libxc_number, const double rho[2], const double sigma[3], double *eps_out);

/* The semilocal energy density of a definition at that point, sum_k c_k rho eps_k, in hartree per bohr^3. */
AIM_API int32_t aim_ks_definition_energy_density(
    const aim_ks_xc_definition *def, const double rho[2], const double sigma[3], double *e_out);

/* AIM_OK when aim partitions the definition. Otherwise AIM_ERR_UNSUPPORTED, and reason (nullable) receives the
 * name of why: ks_definition_version_unsupported, ks_definition_unknown_key, ks_noncollinear_spinor_functional_unsupported,
 * ks_manifest_exchange_convention_unsupported, ks_range_separated_exchange_not_implemented or
 * ks_component_<number>_not_implemented (HOST_SYNC_SPEC.md, "Kohn-Sham exchange-correlation definition"). */
AIM_API int32_t aim_ks_definition_support(const aim_ks_xc_definition *def, char *reason, size_t reason_cap);

/* Installs the Kohn-Sham model of a definition on a determinant: the determinant exchange of the orbitals scaled
 * by alpha, tier AIM_XC_KS_DFT, and the definition (for the semilocal energy). The handle must be a one-component
 * determinant with integer occupations. AIM_ERR_UNSUPPORTED (nothing changed, the pair density stays as it was) for
 * a definition that aim does not partition or a handle that is not a determinant. */
AIM_API int32_t aim_wfn_set_ks_definition(aim_wfn *wfn, const aim_ks_xc_definition *def);

/* The definition of a Kohn-Sham model handle; AIM_ERR_UNSUPPORTED for any other handle. */
AIM_API int32_t aim_wfn_ks_definition(const aim_wfn *wfn, aim_ks_xc_definition *out);

/* The semilocal exchange-correlation energy density of a Kohn-Sham model handle at a point, hartree per bohr^3, from
 * the occupied orbitals (spin densities and their gradients). AIM_ERR_UNSUPPORTED for another handle. */
AIM_API int32_t aim_wfn_ks_energy_density(const aim_wfn *wfn, const double xyz[3], double *e_out);

/* The semilocal exchange-correlation energy of a Kohn-Sham model handle over all space, by atom-centred quadrature
 * with Becke weights (independent of the basin partition), in hartree; *error_out (nullable) receives the difference
 * between the finest grid and the one before. */
AIM_API int32_t aim_ks_molecular_xc_energy(aim_ctx *ctx, const aim_wfn *wfn, double *exc_out, double *error_out);

/* The semilocal exchange-correlation energy of each zero-flux basin of a Kohn-Sham model handle: exc_out[a] is the integral of
 * the semilocal energy density over the basin of atom a (n_atoms entries, the atoms of the handle), by the adaptive basin
 * integrator that gives the basin energies (the energy channel of a view whose integrand is the semilocal energy density alone),
 * and *sum_out (nullable) their sum, which is the semilocal energy of the molecule within the integration error. Their sum
 * agrees with aim_ks_molecular_xc_energy, which no basin enters, and with the host's exchange_correlation term within the
 * limits of the two quadratures. AIM_ERR_UNSUPPORTED for another handle; AIM_ERR_CONVERGE as aim_integrate_basins. */
AIM_API int32_t aim_ks_basin_xc_energies(aim_ctx *ctx, const aim_wfn *wfn, int32_t n_atoms, double *exc_out, double *sum_out);

/* The limit of a comparison of the semilocal exchange-correlation energy with a host's number, in hartree: both are
 * quadratures. It is the larger of AIM_KS_XC_LIMIT_FLOOR (the precision of a production DFT grid of the hosts, the
 * reference precision of the host's number) and ten times the error estimate of aim's own quadrature. */
#define AIM_KS_XC_LIMIT_FLOOR 1e-4
AIM_API double aim_ks_xc_limit(double quadrature_error);

#ifdef __cplusplus
}
#endif

#endif /* AIM_KS_DFT_H */

/* include/aim/wfn.h */
/*
 * aim/wfn.h — Wavefunctions, WFN/WFX/4C-spinor loaders, EM/freq/frames, state checks & selectors
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_WFN_H
#define AIM_WFN_H


#ifdef __cplusplus
extern "C" {
#endif

AIM_API aim_wfn *aim_wfn_create_gto(
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t n_shells,
    const int32_t *shell_atom,
    const int32_t *shell_l,
    const int32_t *shell_nprim,
    const double *prim_exponents,
    const double *prim_coeffs,
    int32_t is_cartesian,
    int32_t coeffs_are_norm,
    int32_t n_orbitals,
    const double *orbital_occupations,
    const double *orbital_coeffs);

/* Optional source-basis archive carried beside the canonical unrolled primitive basis.
 * Each entry is one contraction vector. Multiple entries may share group_index when they
 * are separate contractions of one native shell; entries in a group must have identical
 * center, angular momentum, Cartesian/spherical form, primitive exponents, and normalization
 * convention. primitive_offsets has n_shells + 1 entries and indexes exponents and
 * contraction_coefficients. All center indices and offsets are zero-based. The data are
 * descriptive: they do not alter the wavefunction or its density. WFX-3 and AIM HDF5 store
 * this archive independently from their required unrolled primitive representation. */
typedef struct aim_wfn_basis_shells {
    int32_t n_shells;
    int32_t n_primitives;
    const int32_t *center_index;                 /* [n_shells] */
    const int32_t *angular_momentum;             /* [n_shells] */
    const int32_t *is_cartesian;                 /* [n_shells], 0 spherical, 1 Cartesian */
    const int32_t *group_index;                  /* [n_shells], native shell identity */
    const int32_t *coefficients_are_normalized;  /* [n_shells], 0 or 1 */
    const int32_t *primitive_offsets;            /* [n_shells + 1] */
    const double *exponents;                     /* [n_primitives] */
    const double *contraction_coefficients;      /* [n_primitives] */
} aim_wfn_basis_shells;

/* The view borrows storage from wfn and remains valid until the handle is changed or destroyed.
 * With no retained source scheme, returns AIM_OK with n_shells == n_primitives == 0 and all
 * pointers NULL. Setting an empty view clears an existing archive. Invalid data leave wfn as-is. */
AIM_API int32_t aim_wfn_get_basis_shells(const aim_wfn *wfn, aim_wfn_basis_shells *view_out);
AIM_API int32_t aim_wfn_set_basis_shells(aim_wfn *wfn, const aim_wfn_basis_shells *basis);

/* Direct in-memory raw-primitive constructor for host quantum-chemistry packages
 * (DIRAC, Dalton, OpenMolcas, PySCF) — produces the exact same aim_wfn handle as
 * exporting AIM-WFX-3.0 without touching disk:
 *   prim_center_0based : [n_prims] 0-based atom index (0 .. n_atoms - 1)
 *   prim_keith_type    : [n_prims] Keith primitive type 1..84 (ignored if prim_lxyz_explicit != NULL)
 *   prim_lxyz_explicit : nullable [3 * n_prims] explicit (lx, ly, lz) triples, used instead of prim_keith_type
 *   prim_exponents     : [n_prims] Gaussian exponents alpha_p
 *   mo_occ             : [n_mo] spin-summed orbital/channel occupations
 *   mo_prim_coeffs     : [n_mo * n_prims] row-major unnormalized primitive coefficients
 *   rdm1_mo_optional   : nullable [n_mo * n_mo] non-diagonal 1-RDM (e.g. ZVEC_RELAXED / CI_UNRELAXED / CC_LAMBDA_UNRELAXED)
 *   check_unit_mos     : 1 checks scalar MO orthonormality and allows construction of a determinant exchange
 *                        cumulant when the occupation and overlap checks pass. Use 1 only for a host-certified
 *                        determinant; orthonormal KS orbitals and natural orbitals alone do not determine its pair
 *                        density. Use 0 for other multi-electron states, including split spinor channels, which
 *                        start at AIM_XC_UNAVAILABLE. With 0, ortho_err_out reports the population trace residual
 *                        rather than an orbital orthonormality error. Validate the host metric separately and
 *                        attach an actual state-bound pair tensor when available. One electron has an exact zero pair.
 * Angular momentum: shells and primitives of total lx + ly + lz <= AIM_MAX_ANGULAR_MOMENTUM (16) are
 * supported across occupied orbitals, cumulants, active 2-RDMs, AIM-WFX-3.0, and .aimh5. A negative lx,
 * ly or lz gives AIM_ERR_ARG; a total above AIM_MAX_ANGULAR_MOMENTUM gives AIM_ERR_UNSUPPORTED. Classic
 * and wide .wfn integer TYPE ASSIGNMENTS remain restricted to Keith types 1..84 (l <= 6). With rdm1_mo_optional
 * the angular-momentum bound is validated uniformly on the stored primitives.
 * aim_wfn_set_cumulant_modes and aim_wfn_set_active_2rdm validate that every active primitive satisfies
 * lx + ly + lz <= AIM_MAX_ANGULAR_MOMENTUM (16) and otherwise return AIM_ERR_UNSUPPORTED.
 * Numbers: every Gaussian exponent must be finite and within [1e-30, 1e30], and every charge, coordinate, occupation,
 * coefficient and 1-RDM element finite, and no coordinate beyond 1e6 bohr; otherwise the result is NULL with
 * AIM_ERR_ARG (a file with such a coordinate: AIM_ERR_PARSE). The Wolfram mirror and bridge do not apply the
 * 1e6 bohr bound themselves. At most 46340 primitives
 * and orbitals (AIM_ERR_RANGE). aim_wfn_create_gto applies the same rules to its numbers, takes at most 46340
 * orbitals and AO functions, and returns NULL otherwise.
 * aim_wfn_set_edf_primitives and aim_wfn_set_cumulant_modes return AIM_ERR_ARG for such values and leave the
 * handle as it was. */
AIM_API aim_wfn *aim_wfn_create_raw_prims(
    int32_t n_atoms,
    const double *nuclear_charges,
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

/* Native 64-bit integer (ILP64 / INTEGER*8 / Julia Int64) host wavefunction constructors.
 * Every count/index is range-checked to valid runtime bounds (returning NULL + AIM_ERR_RANGE on overflow). */
AIM_API aim_wfn *aim_wfn_create_gto_i64(
    int64_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int64_t n_shells,
    const int64_t *shell_atom,
    const int64_t *shell_l,
    const int64_t *shell_nprim,
    const double *prim_exponents,
    const double *prim_coeffs,
    int64_t is_cartesian,
    int64_t coeffs_are_norm,
    int64_t n_orbitals,
    const double *orbital_occupations,
    const double *orbital_coeffs);

AIM_API aim_wfn *aim_wfn_create_raw_prims_i64(
    int64_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int64_t n_prims,
    const int64_t *prim_center_0based,
    const int64_t *prim_keith_type,
    const int64_t *prim_lxyz_explicit,
    const double *prim_exponents,
    int64_t n_mo,
    const double *mo_occ,
    const double *mo_prim_coeffs,
    const double *rdm1_mo_optional,
    int64_t check_unit_mos,
    double *ortho_err_out,
    int64_t *perm_repaired_out,
    int64_t *status_out);

/* Auto mode for molecules (d = 0).
 * Given ONLY atomic charges Z[n_atoms] and Cartesian coordinates atom_xyz[3*n_atoms] in bohr
 * (with net_charge = 0 and multiplicity = 0 selecting neutral lowest spin automatically),
 * builds a tight-nucleus Spherical-Harmonic GTO basis, evaluates analytical McMurchie-Davidson
 * 1e/2e integrals, solves RHF/ROHF SCF with direct J/K (no nao^4 storage; exact 1e for N_e = 1), and returns
 * aim_wfn*, or NULL if the SCF did not converge or converged to a state that is not aufbau (an occupied orbital above a virtual
 * one of the effective Fock operator by more than 1e-5 Ha); aim_last_error_detail() says which.
 *
 * A closed-shell state whose density occupies the members of a degenerate shell of the core Hamiltonian unlike one another is
 * a broken-symmetry candidate. Auto mode compares the symmetric configurations of its shell (the shell completed, the shell
 * emptied, each with whole degenerate levels) and returns the broken state only when that comparison is certified. If a
 * split-shell branch cannot be resolved or certified, the call returns NULL with the reason in aim_last_error_detail().
 * Setting sym.mode=off requests a C1 calculation; it can return the lower broken-symmetry state without an automatic
 * symmetry-breaking flag. When a branch is certified as broken, aim_wfn_scf_flag(wfn) and, right after the call,
 * aim_last_error_detail() give the words ("symmetry-broken solution: the shell of 2 degenerate orbitals ... the symmetric
 * configurations are not lower (the shell filled: higher by 0.79 Ha; ...): genuine broken symmetry; the symmetric
 * multiconfigurational state is available through GASSCF"); a state whose density breaks the axial symmetry of a linear
 * molecule without splitting such a shell says so; so does a closed-shell state whose density keeps fewer of the operations of
 * the point group of the integrals than they have, with neither of those causes (the lowest closed shell of the planar rectangle
 * of [4]annulene in the compact basis keeps 4 of the 8 operations of D2h): its symmetric configuration is not compared, and it
 * is flagged whatever sym.mode is, the group being built for the comparison; "" when nothing is flagged.
 *
 * A stationary state with a certified negative orbital-Hessian mode (a saddle: the dense inertia up to 64 rotations, a
 * negative-mode search up to 400 rotations and 120 AOs) is never returned; the call follows the mode to the lower state. A
 * state that breaks the continuous axial symmetry of a linear molecule is one of a continuous orbit of equal states (the
 * rotations about the axis) and is returned polished and, when a verified rotation fixes it, in one canonical orientation, so
 * that the molecule translated or computed with and without symmetry has the same density matrix (the flag says when the
 * orientation could not be fixed).
 *
 * The basis is a code-test basis (CONVENTIONS.md, Section 5, Molecular Auto Mode): use the result to partition a density
 * and to exercise the code, not for energies, states or response properties; the lowest RHF state of HF, OH-, HNC, and of CO,
 * N2, HCN, CN-, HCO+ and other linear molecules that CONVENTIONS.md lists (whose cylindrical state is a saddle), is a
 * symmetry-broken one. Use a host-computed wavefunction for chemistry. */
AIM_API aim_wfn *aim_wfn_from_geometry(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    double *scf_energy_out);

/* The flag that the native SCF left on a wavefunction (see aim_wfn_from_geometry), "" if there is none or the wavefunction did not
 * come from the native SCF. The string belongs to the wavefunction. */
AIM_API const char *aim_wfn_scf_flag(const aim_wfn *wfn);

/* Native real RHF/ROHF refinement report. Stability is classified only when the exact orbital Hessian
 * inertia was checked; a large space may be stationary with stability left unclassified. */
#define AIM_SCF_STABILITY_UNCLASSIFIED 0
#define AIM_SCF_STABILITY_STABLE       1
#define AIM_SCF_STABILITY_UNSTABLE     2
typedef struct aim_scf_solve_report {
    int32_t status;                 /* AIM_OK, AIM_ERR_CONVERGE, or setup/integral error */
    int32_t converged;              /* the recomputed current-Hamiltonian orbital gradient met tolerance */
    int32_t stationary;             /* 1 only after energy, S-orthogonality, and projected gradient checks */
    int32_t stability_status;       /* AIM_SCF_STABILITY_*; stable means positive exact Hessian on this tangent */
    int32_t iterations;             /* accepted or rejected trust-region trials */
    int32_t n_rotations;            /* nonredundant occupation-changing orbital rotations */
    int32_t symmetry_ops_used;      /* operations in final reduced J/K build; 1 means C1, including when a nontrivial
                                     * density stabilizer moves no shell */
    int32_t symmetry_builds;        /* all base/trial J/K builds in this solve */
    int32_t symmetry_builds_reduced;/* builds that used a certified non-C1 group */
    int32_t symmetry_builds_full;   /* builds that used every verified operation */
    int64_t symmetry_quartets_computed;
    int64_t symmetry_quartets_equivalent;
    double  energy_ha;              /* total electronic plus nuclear energy for the Hamiltonian actually solved */
    double  orbital_gradient_max;   /* largest absolute unscaled nonredundant gradient component, hartree */
    double  overlap_defect;         /* largest |C^T S C - I| of the returned occupied orbitals */
    double  seed_overlap_defect;    /* same check on the incoming occupied orbitals; NaN for geometry guesses */
    double  hessian_min_eigenvalue; /* hartree; NaN when stability_status is unclassified */
    double  hessian_symmetry_error; /* relative dense HVP transpose mismatch; NaN when inertia was not checked */
    double  hvp_linearity_error;    /* relative H(a + 2b) - H(a) - 2H(b) residual from the exact integral handle */
    char    symmetry_group[16];     /* certified integral group available to density selection; it can be non-C1 when
                                     * the final J/K build is C1 */
    char    integral_provider[40];  /* "internal" or the explicit provider name/version */
    char    detail[200];            /* empty on success, otherwise the reason in words */
} aim_scf_solve_report;

/* Native unrestricted-HF report. The nested SCF report contains convergence,
 * exact joint alpha/beta tangent stability, HVP and aggregate diagnostics.
 * The additional fields retain the two spin-channel gradient and metric
 * diagnostics separately. */
typedef struct aim_uhf_solve_report {
    aim_scf_solve_report scf;
    int32_t n_alpha;
    int32_t n_beta;
    int32_t n_alpha_rotations;
    int32_t n_beta_rotations;
    double alpha_orbital_gradient_max;
    double beta_orbital_gradient_max;
    double alpha_overlap_defect;
    double beta_overlap_defect;
    double alpha_seed_overlap_defect;
    double beta_seed_overlap_defect;
    int32_t alpha_aufbau_ok;
    int32_t beta_aufbau_ok;
    double alpha_aufbau_gap;
    double beta_aufbau_gap;
} aim_uhf_solve_report;

/* Experimental preview for 0.0.4: refine a supported scalar determinant in the Hamiltonian and exact AO basis carried by seed_wfn.
 * The seed is immutable; the returned wavefunction is independently owned. multiplicity = 0 infers
 * the seed's high-spin ROHF target (or closed-shell RHF); positive values select that target and must
 * match the seed's integer occupations. For an unrolled WFX basis, the exact archived shell basis is
 * reconstructed and checked against every stored orbital; a missing or inconsistent archive is refused.
 * The solver recomputes overlap, one-electron Hamiltonian, direct J/K, total energy, orbital stationarity
 * and overlap orthonormality. Unsupported operators, complex, correlated, magnetic, or time-dependent
 * states are refused. An attached state/RDM archive is refused until refinement can emit a freshly bound
 * archive for the reoptimized determinant. WFX field or response metadata that the refinement route cannot
 * preserve is also refused. A stationary seed is a root request: the returned energy and separate
 * alpha/beta occupied projectors must match it, and a certified unstable stationary seed is refused
 * rather than followed through an instability escape. A nonstationary seed continues from its fixed
 * occupied spin blocks and need not match the endpoint. Mixed-spin/UHF occupation patterns are not
 * supported by this entry point. Ordinary LOWEST geometry entry points try analytic
 * Newton from core-Hamiltonian and density-derived effective-Fock orbitals.
 * Ambiguous occupation, root, stability, or convergence cases use the
 * established multistart selection as an initializer; a legacy result is not
 * returned unless analytic Newton verifies the same stationary state. */
AIM_API aim_wfn *aim_wfn_run_scf(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    int32_t multiplicity,
    aim_scf_solve_report *report_out);

/* Explicit real scalar UHF refinement. n_alpha/n_beta are integer electron
 * counts carried through two independent spatial-orbital frames. The exact
 * analytic Newton Hessian includes cross-spin Coulomb response and separate
 * same-spin exchange response. The full joint tangent inertia is reported for
 * spaces of at most 64 rotations; larger spaces remain unclassified. This
 * entry point accepts supported scalar determinant seeds. An initially
 * stationary unstable seed is refused as a root-preserving request. State-
 * specific WFX identity and attached state/RDM archives are refused because
 * the newly optimized determinant has a different state identity and no
 * matching source archive. */
AIM_API aim_wfn *aim_wfn_run_uhf(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    int32_t n_alpha,
    int32_t n_beta,
    aim_uhf_solve_report *report_out);

/* Test-basis geometry convenience entry for explicit UHF spin populations.
 * The returned determinant is computed with the native code-test Gaussian
 * basis described for aim_wfn_from_geometry; it is suitable for code and
 * density exercises, not chemistry-quality energy claims. */
AIM_API aim_wfn *aim_wfn_from_geometry_uhf(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t n_alpha,
    int32_t n_beta,
    double *scf_energy_out,
    aim_uhf_solve_report *report_out);

/* Uniform electric field in atomic units (NULL for zero). The total SCF energy includes the
 * electronic +E.r and nuclear -sum_A Z_A E.R_A terms about the coordinate origin. */
AIM_API aim_wfn *aim_wfn_from_geometry_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const double electric_field_xyz[3],
    double *scf_energy_out);

/* Explicit target for named- and explicit-basis native geometry SCF entry
 * points below. LOWEST retains the ordinary lowest-Aufbau stationary-state
 * policy. FULL_GROUP requests a stationary determinant whose alpha and beta
 * densities each preserve the certified full finite or continuous axial group;
 * it returns NULL when that state cannot be initialized, converged, or
 * certified, without falling back to LOWEST. The target may lie above a
 * separate lower symmetry-broken stationary state. Its unrestricted stability
 * and symmetry-preserving tangent stability are reported independently. The
 * FULL_GROUP Newton route remains an experimental preview; LOWEST uses the
 * ordinary analytic-Newton route and root-selection policy. */
typedef enum aim_scf_state_target {
    AIM_SCF_TARGET_LOWEST = 0,
    AIM_SCF_TARGET_FULL_GROUP = 1
} aim_scf_state_target;

/* The compact built-in basis of aim_wfn_from_geometry with an explicit SCF target. AIM_SCF_TARGET_FULL_GROUP is the stationary
 * determinant that keeps the whole certified group of the geometry (the cylindrical state of a linear molecule), which can be a
 * saddle above a lower symmetry-broken one (HF and CO in this basis); it returns NULL where that state cannot be certified. The
 * seed of a symmetric GASSCF ground state (aim_gasscf_ensemble_spec_create_symmetric_ground) is this determinant. */
AIM_API aim_wfn *aim_wfn_from_geometry_target(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    double *scf_energy_out);

/* Native nonrelativistic point-nucleus scalar RHF/ROHF from a named Gaussian basis. The
 * built-in contracted names are sto-3g, cc-pvdz, aug-cc-pvdz, 6-31g**, epr-ii, and
 * epr-iii, with catalog-specific element coverage. The uncontracted dyall-v2z basis
 * is available for H through Og. Unlike
 * aim_wfn_from_geometry[_field], this entry does not select the compact
 * code-test basis. The exact contracted shell data and determinant are
 * retained on the returned wavefunction; multiplicity zero selects the
 * lowest-spin value compatible with the electron count. */
AIM_API aim_wfn *aim_wfn_from_geometry_basis_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const char *basis_name,
    const double electric_field_xyz[3],
    double *scf_energy_out);

AIM_API aim_wfn *aim_wfn_from_geometry_basis(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const char *basis_name,
    double *scf_energy_out);

AIM_API aim_wfn *aim_wfn_from_geometry_basis_target_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const char *basis_name,
    const double electric_field_xyz[3],
    double *scf_energy_out);

/* Field-free convenience for the same strict target policy. */
AIM_API aim_wfn *aim_wfn_from_geometry_basis_target(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const char *basis_name,
    double *scf_energy_out);

/* Native nonrelativistic point-nucleus scalar RHF/ROHF from explicit contracted Gaussian shells. Shell
 * records with l >= 2 must use one common spherical/Cartesian convention; s and p
 * shell labels are equivalent. All shells must use one common
 * primitive-normalization convention, as required by the current analytic
 * integral core. The input is copied and retained as the exact source-basis
 * archive; group_index may bind multiple contractions of one native shell.
 * Multiplicity zero selects the lowest-spin value compatible with the
 * electron count. */
AIM_API aim_wfn *aim_wfn_from_geometry_shells_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const aim_wfn_basis_shells *basis,
    const double electric_field_xyz[3],
    double *scf_energy_out);

AIM_API aim_wfn *aim_wfn_from_geometry_shells(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const aim_wfn_basis_shells *basis,
    double *scf_energy_out);

AIM_API aim_wfn *aim_wfn_from_geometry_shells_target_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const aim_wfn_basis_shells *basis,
    const double electric_field_xyz[3],
    double *scf_energy_out);

/* Field-free convenience for the same strict target policy. */
AIM_API aim_wfn *aim_wfn_from_geometry_shells_target(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    aim_scf_state_target target,
    const aim_wfn_basis_shells *basis,
    double *scf_energy_out);

/* Attach AIMAll / ECP <EDF> core electron density primitives:
 * rho_EDF(r) = sum_k edf_coeff[k] * |r - R_{edf_atom[k]}|^0 * x^lx y^ly z^lz exp(-edf_exp[k] |r - R|^2) */
AIM_API int32_t aim_wfn_set_edf_primitives(
    aim_wfn *wfn,
    int32_t n_edf,
    const int32_t *edf_atom,
    const int32_t *edf_type,
    const double *edf_exp,
    const double *edf_coeff);

/* Nuclear charge model of the Hamiltonian the handle was solved with. zeta[a] = 0 is a point nucleus (the default);
 * zeta[a] > 0 is the Gaussian charge density (zeta/pi)^(3/2) exp(-zeta r^2) of nucleus a, in bohr^-2 (the
 * Visscher-Dyall model of AIM-WFX <Nuclear Gaussian Exponents>), whose potential is Z erf(sqrt(zeta) r)/r. The model
 * enters the nuclear attraction integrals, the molecular energy and the nuclear potential and field of the regional
 * (basin) energies; the nuclear repulsion stays Z_A Z_B / R_AB for distinct centres. A NULL zeta, or one that is zero
 * everywhere, restores point nuclei. Entries must be finite and not negative; a refused call changes nothing. Set the
 * model before computing anything from the handle: integral handles created earlier no longer match it
 * (aim_ints_create_with_provider refuses a handle whose model has a Gaussian nucleus, for the provider ABI carries only
 * point charges). aim_wfn_get_nuclear_gaussian_exponents writes min(n_atoms, capacity) values (zeros for point
 * nuclei) and returns the number of atoms in *n_out (nullable). */
AIM_API int32_t aim_wfn_set_nuclear_gaussian_exponents(aim_wfn *wfn, const double *zeta);
AIM_API int32_t aim_wfn_get_nuclear_gaussian_exponents(
    const aim_wfn *wfn, int32_t capacity, double *zeta_out, int32_t *n_out);

/* The one-electron Hamiltonian a state file declares (AIM-WFX <Relativistic Hamiltonian>, first word in upper case,
 * and <Model>); both empty for a handle that declares none (an API-built or plain scalar handle). AIM evaluates the
 * nonrelativistic kinetic energy and nuclear attraction, so it evaluates the one-electron term of a host energy only
 * when no Hamiltonian is declared or the declared one is the Levy-Leblond nonrelativistic limit (LEVY-LEBLOND or
 * LEVY_LEBLOND). Any other declared Hamiltonian (SF-X2C, 2C-X2C, DKH, ZORA, 2C-ECP, ... or an unknown label), and a
 * model naming one when no Hamiltonian is declared, has a one-electron operator AIM does not evaluate: the functions
 * return 0 and write host_one_electron_operator_<family>_not_evaluated (family x2c, dkh, zora, bss, ecp, 4c, or the
 * declared label in lower case) to reason_out (nullable); they return 1 when the operator is evaluated, a negative
 * status for bad arguments. A comparison with a host term must not read a mismatch in a term AIM does not evaluate
 * as a failure, nor a match as a pass (CONVENTIONS.md 4.4). */
AIM_API int32_t aim_hamiltonian_one_electron_evaluated(
    const char *label, const char *model, char *reason_out, size_t reason_cap);
AIM_API int32_t aim_wfn_get_hamiltonian(
    const aim_wfn *wfn, char *label_out, size_t label_cap, char *model_out, size_t model_cap);
AIM_API int32_t aim_wfn_one_electron_operator_evaluated(const aim_wfn *wfn, char *reason_out, size_t reason_cap);

/* Role of a centre in the energy accounting. A centre without charge is a ghost, whether or not it carries basis
 * functions. A centre with charge and no function centred on it (no basis function, large or small component, and
 * no <EDF> primitive) is an external point charge, as the centres DIRAC marks NOORBT (.NUCLEUS ... NOBASIS, the
 * *.PC centres of an embedding): its attraction of the electrons and its repulsion with the nuclei are part of the
 * Hamiltonian, but the repulsion among external point charges is not, in the energy of the host and in AIM's molecular
 * and basin energies alike (CONVENTIONS.md 4.2). Every other charged centre is a nucleus. A handle assigns the roles
 * when its functions are known; aim_wfn_center_role returns the role (AIM_CENTER_*) or a negative status for a bad
 * handle or index. aim_wfn_external_charge_self_energy returns the omitted repulsion, the signed sum over pairs of
 * external charges of q_k q_l / R_kl (negative for a solvent of opposite charges), and the number of such centres
 * (nullable); zero for none. */
#define AIM_CENTER_NUCLEUS 0
#define AIM_CENTER_GHOST 1
#define AIM_CENTER_EXTERNAL_CHARGE 2
AIM_API int32_t aim_wfn_center_role(const aim_wfn *wfn, int32_t atom);
AIM_API int32_t aim_wfn_external_charge_self_energy(const aim_wfn *wfn, double *energy_out, int32_t *n_external_out);

AIM_API int32_t aim_wfn_set_cumulant_modes(
    aim_wfn *wfn,
    int32_t n_modes,
    const double *mode_lambdas,
    const double *mode_ao_mats);

AIM_API int32_t aim_wfn_set_1e_exact_cumulant(aim_wfn *wfn);
/* Exchange cumulant -sum_spin |gamma_spin(r1, r2)|^2 of the single determinant fixed by the occupations (and, for
 * handles from a spin-labelled .wfx or aim_wfn_from_geometry, the orbital spins): occupations 0 or 2 (within 1e-6), at most one
 * singly occupied orbital without a spin label, or spin-labelled orbitals of occupation 0 or 1. Anything else
 * (fractional occupations, several unlabelled singly occupied orbitals) returns AIM_ERR_UNSUPPORTED and leaves
 * the handle at AIM_XC_UNAVAILABLE. The orbitals must be orthonormal within each spin; this call does not test it.
 * A handle withheld for a reason the occupations do not show (spin-orbit spinors, spinor channel rows,
 * non-orthonormal orbitals, unreadable pair data in the file) refuses this call as well. A refused call leaves a
 * handle with an exact 2-RDM unchanged. aim_wfn_set_1e_exact_cumulant refuses more than one electron.
 * aim_wfn_set_cumulant_modes is taken at the caller's word; with n_modes = 0 it asks for Hartree only.
 * While a handle is unavailable, aim_wfn_xc_info reports AIM_XC_UNAVAILABLE and every BIE request returns
 * AIM_ERR_UNSUPPORTED; explicit aim_wfn_set_cumulant_modes or aim_wfn_set_active_2rdm supply a pair density.
 * A handle from aim_wfn_create_gto with more than one electron carries no cumulant (AIM_XC_NONE, Hartree only)
 * until one is set. */
AIM_API int32_t aim_wfn_set_rhf_exchange_cumulant(aim_wfn *wfn);

/* Attach correlated active-space 1-RDM & chemist 2-RDM P2[p,q,r,s] (e.g. KS-SA-GASSCF / CASSCF / FCI):
 *   n_inact       : number of doubly-occupied inactive core MOs
 *   inact_mo_idx  : nullable [n_inact] 0-based MO indices (NULL => 0 .. n_inact - 1)
 *   n_act         : number of correlated active MOs
 *   act_mo_idx    : nullable [n_act] 0-based MO indices (NULL => n_inact .. n_inact + n_act - 1)
 *   ref_mo_C      : nullable [n_ref_mo * nao] reference MO matrix if wfn->no_C was rotated to NOs
 *   rdm1_act      : [n_act * n_act] spin-summed active 1-RDM (trace = N_act)
 *   rdm2_act_chem : [n_act^4] chemist (pq|rs) spin-summed active 2-RDM (trace P2[p,p,r,r] = N_act*(N_act-1);
 *                   0.5*N_act*(N_act-1) PV-scaled tensors are auto-detected and normalized)
 * Active and inactive indices must identify distinct orthonormal reference MOs. The real RDMs must be finite and
 * Hermitian. P2 obeys particle exchange and, after normalization, sums over its last two equal indices to
 * (N_act - 1) * rdm1_act. The trace and contraction checks use 1e-6 times the larger of 1 and the expected magnitude.
 * An inconsistent tensor or a total electron count differing from the handle by more than 1e-3 is refused with
 * AIM_ERR_UNSUPPORTED. A handle without an earlier exact 2-RDM is then unavailable. */
AIM_API int32_t aim_wfn_set_active_2rdm(
    aim_wfn *wfn,
    int32_t n_inact,
    const int32_t *inact_mo_idx,
    int32_t n_act,
    const int32_t *act_mo_idx,
    const double *ref_mo_C,
    const double *rdm1_act,
    const double *rdm2_act_chem);

/* Attach or query a correlated spin-density 1-RDM D_spin = D_alpha - D_beta [nao * nao]
 * in the AO basis (symmetric, Tr(S * D_spin) == two_spin_S within 1e-4) and exact <S^2>
 * metadata (e.g. from spin-pure GASSCF/CASSCF or external multiconfigurational hosts). */
AIM_API int32_t aim_wfn_set_spin_1rdm(
    aim_wfn *wfn,
    int32_t two_spin_S,
    double s2_expectation,
    const double *dm_spin_ao);
AIM_API int32_t aim_wfn_get_spin_1rdm(
    const aim_wfn *wfn,
    int32_t *two_spin_S_out,
    double *s2_expectation_out,
    int32_t capacity,
    double *dm_spin_ao_out);

/* Unified loader for classic .wfn, arbitrary-width free-form Wide-WFN, .wfx / AIM-WFX-3.0 and Molden files:
 * automatically computes analytic primitive overlap S and verifies MO/NO orthonormality
 * (detecting and repairing third-party f/g/h shell permutations when present).
 * A Molden file (a path ending .molden or .molden.input, or any file whose first line is [Molden Format]) is
 * read by the Molden import below: format_out is AIM_FMT_MOLDEN, ortho_err_out the orthonormality error of the
 * orbitals under the convention that the import used, perm_repaired_out 1 when that is not the format's own
 * (aim_wfn_get_import_record says which one and what the error was under the standard one). A Molden file names no
 * method, so its pair density is unavailable (aim_molden_options declares a determinant); a refused file returns
 * NULL with AIM_ERR_UNSUPPORTED (what the import cannot represent) or AIM_ERR_PARSE (a file that contradicts itself)
 * and a named reason in aim_last_error_detail().
 * Files with small-component (four-component) spinor blocks are refused with AIM_ERR_UNSUPPORTED: the scalar
 * orbitals hold the large component only. Two-component spinor files load (density and kinetic energy), but unless
 * the Hamiltonian is spin free and the shells are closed (or a spin-free file carries <Active 2-RDMs>) the handle is
 * AIM_XC_UNAVAILABLE. So is any file whose occupations, <Molecular Orbital Spin Types>, alpha/beta electron
 * counts and <Active 2-RDMs> do not determine the pair density (see aim_wfn_set_rhf_exchange_cumulant); an
 * <Active 2-RDMs> section with values missing, non-finite or inconsistent is such a case.
 * A <2RDM Block> is used only with the unrelaxed (CI_UNRELAXED) 1-RDM of the same state ordinal, or with the
 * coupled-cluster 1-RDM of that ordinal whose host wrote the pair (a coupled-cluster pair is the Hermitian part of the
 * host's raw density, CONVENTIONS.md 4.9; a file that does not declare it has none, and none is inferred). When the
 * selected 1-RDM is ZVEC_RELAXED (a plain load prefers it) or a coupled-cluster kind without a pair of its own, or the
 * ordinals differ, the file's pair density is not used: the
 * load succeeds, the handle is AIM_XC_UNAVAILABLE (aim_wfn_xc_info), and BIE requests return
 * AIM_ERR_UNSUPPORTED, while the density, its derivatives and the basins stay available.
 * Incomplete one-particle data are refused with AIM_ERR_PARSE: a block with too few or too many or non-finite
 * values, a block opened and not closed, a .wfn without END DATA, an extended .wfx without <End of WFX File>, or a
 * handle whose electron count differs from <Number of Electrons> by more than 1e-3. A file without the optional
 * markers that is cut exactly between blocks cannot be recognised. In spin-free X2C files the orbitals give the
 * determinant and its exchange, but G and E_BIE use non-relativistic operators: E_BIE is not the source energy.
 * Known limits: a self-consistent .wfx that stores a density as non-orthonormal rows (for instance a picture-change
 * corrected density) is refused with AIM_ERR_PARSE, because the electron count is compared with the sum of the row
 * occupations. In a .wfn the mark of an unavailable pair density is the line after END DATA: a file cut there, or
 * rewritten by a tool that stops at END DATA, loads with exchange if its occupations look like a determinant.
 * Orthonormality is judged to 1e-3. */
AIM_API aim_wfn *aim_wfn_load_file(
    const char *path,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out);

AIM_API aim_wfn *aim_wfn_load_wfx(const char *wfx_path, int32_t *status_out);

/* The density kinds of a state-specific one-particle density (CONVENTIONS.md 4.9, "Density kinds"). The tokens are
 * PRIMARY_ORBITALS (the file's primary orbital payload; SCF and DHF name the same selection),
 * CI_UNRELAXED (expectation value of a variational wavefunction, no orbital response),
 * ZVEC_RELAXED (response density with orbital relaxation),
 * CC_LAMBDA_UNRELAXED (a coupled-cluster ground state from its Lambda and T amplitudes, no orbital response) and
 * EOM_CC_UNRELAXED (an EOM-CC state from its left and right vectors, no orbital response).
 * The two coupled-cluster kinds store the Hermitian part of a density that is not Hermitian and need not be
 * N-representable: its natural occupations may leave [0, 1] (spin orbitals) or [0, 2] (spatial orbitals), and AIM keeps
 * them as stored. No pair density follows from them: it is unavailable unless the producer states a pair of its own, of the
 * same kind and the same state (aim_cc_pair_report_load says what that pair is and what its Hermitian part dropped). */
typedef enum {
    AIM_WFX_DEFAULT_ORBITALS = 0,
    AIM_WFX_CI_UNRELAXED = 1,
    AIM_WFX_ZVEC_RELAXED = 2,
    AIM_WFX_CC_LAMBDA_UNRELAXED = 3,
    AIM_WFX_EOM_CC_UNRELAXED = 4
} aim_wfx_density_kind;

/* The token of a density kind in WFX and AIM-H5 files (exact, case-sensitive; PRIMARY_ORBITALS for
 * AIM_WFX_DEFAULT_ORBITALS), NULL for a value that is no kind. */
AIM_API const char *aim_wfx_density_kind_token(int32_t density_kind);
/* The kind a token names, -1 for any other text. PRIMARY_ORBITALS, SCF and DHF name AIM_WFX_DEFAULT_ORBITALS. */
AIM_API int32_t aim_wfx_density_kind_from_token(const char *token);
/* 1 for a kind that names a state-specific 1-RDM block (every kind but AIM_WFX_DEFAULT_ORBITALS), 0 otherwise. */
AIM_API int32_t aim_wfx_density_kind_is_state_rdm(int32_t density_kind);
/* 1 when no pair density follows from a 1-RDM of this kind: a response density (ZVEC_RELAXED). A coupled-cluster 1-RDM
 * has a pair density only where its host wrote one of the same kind (aim_wfx_density_kind_is_coupled_cluster). 0 for the
 * others. */
AIM_API int32_t aim_wfx_density_kind_has_no_pair_density(int32_t density_kind);
/* 1 for the two coupled-cluster kinds (AIM_WFX_CC_LAMBDA_UNRELAXED, AIM_WFX_EOM_CC_UNRELAXED), 0 for the others. Their pair
 * density is the one their host wrote for the same state and kind, never an inferred one. */
AIM_API int32_t aim_wfx_density_kind_is_coupled_cluster(int32_t density_kind);

typedef enum {
    AIM_WFX_SELECT_STATE_ID = 1,
    AIM_WFX_SELECT_NATIVE_ROOT = 2
} aim_wfx_state_selector_mode;

#define AIM_WFX_STATE_TEXT_CAP 128

/* Exact WFX or AIM-H5 state selector. state_id is a file-local, zero-based int64 ID. Native-root selection requires the
 * producer's root number, its explicit 0/1 index base, and an exact symmetry token. density_kind distinguishes an
 * expectation 1-RDM, a relaxed response 1-RDM, or the file's primary orbital density. A missing or ambiguous match
 * is rejected; it never falls back to a file ordinal. */
typedef struct aim_wfx_state_selector {
    int32_t mode;                    /* enum aim_wfx_state_selector_mode */
    int32_t density_kind;            /* enum aim_wfx_density_kind */
    int64_t state_id;                /* used by AIM_WFX_SELECT_STATE_ID */
    int64_t native_root;             /* used by AIM_WFX_SELECT_NATIVE_ROOT */
    int32_t native_root_index_base;  /* 0 or 1, used by AIM_WFX_SELECT_NATIVE_ROOT */
    const char *symmetry;            /* exact, case-sensitive irrep; required for native-root selection */
} aim_wfx_state_selector;

/* Identity of the selected WFX or AIM-H5 state. state_id and native_root are -1 when unavailable; native_root_resolved
 * is then zero and native_root_index_base is -1. wfx_state and density_kind retain the selected source 1-RDM identity.
 * In a rewritten WFX, that source ordinal can refer to a block in the input file which is absent from the output; it is
 * provenance and does not select an RDM block in the output file. */
typedef struct aim_wfx_state_identity {
    int64_t state_id;
    int64_t native_root;
    int32_t native_root_index_base;
    int32_t native_root_resolved;
    int32_t wfx_state;
    int32_t density_kind;
    int32_t identity_record_present;
    int32_t solved;
    int32_t converged;
    int32_t selected;
    int32_t has_native_root;
    int32_t has_energy;
    double energy_hartree;
    int32_t has_multiplicity;
    int32_t multiplicity;
    int32_t has_spin_projection;
    double spin_projection;
    int32_t has_ensemble_id;
    int64_t ensemble_id;
    char ensemble_label[AIM_WFX_STATE_TEXT_CAP];
    int32_t has_ensemble_member;
    int32_t ensemble_member;
    int32_t has_ensemble_weight;
    double ensemble_weight;
    char producer[AIM_WFX_STATE_TEXT_CAP];
    char method[AIM_WFX_STATE_TEXT_CAP];
    char symmetry[AIM_WFX_STATE_TEXT_CAP];
    char spin_sector[AIM_WFX_STATE_TEXT_CAP];
    char state_label[AIM_WFX_STATE_TEXT_CAP];
    char data_status[AIM_WFX_STATE_TEXT_CAP];
} aim_wfx_state_identity;

/* Select one <State Specific 1-RDMs> block of a scalar or supported two-component WFX.
 * wfx_state is the positive file-local ordinal in the RDM block header. Solver root and symmetry belong to
 * the producer's state metadata. AIM_ERR_UNSUPPORTED means the requested state/kind is absent or the file
 * representation is unsupported. AIM_ERR_PARSE means the records are malformed or the selection is duplicated.
 * The ordinary loader continues to prefer the first ZVEC_RELAXED block, followed by the first CI_UNRELAXED block and
 * then the first coupled-cluster block (CC_LAMBDA_UNRELAXED or EOM_CC_UNRELAXED, whichever comes first). */
AIM_API aim_wfn *aim_wfn_load_wfx_state(const char *path, int32_t wfx_state, int32_t density_kind,
                                             int32_t *status_out);

/* Report the selected 1-RDM source. Both outputs are required. A rewritten WFX can retain this source as provenance
 * while carrying its numerical density in primary orbitals; the reported source ordinal need not name a block in that
 * rewritten file and never causes a missing block to be selected. When neither a selected source nor its provenance is
 * present, both outputs are zero and the function returns AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_wfn_get_wfx_state(const aim_wfn *wfn, int32_t *wfx_state_out, int32_t *density_kind_out);

/* Select by `<AIM RDM State Catalog>` identity. The returned handle retains native identity and reports the
 * one-based catalog ordinal separately from density kind and native root. State IDs are file-local zero-based
 * int64 values; root selection requires exact symmetry and the recorded root index base. Legacy files without
 * identity records remain loadable by the ordinal API above; this exact-identity API returns AIM_ERR_UNSUPPORTED
 * when the requested mapping is absent. */
AIM_API aim_wfn *aim_wfn_load_wfx_state_identity(
    const char *path, const aim_wfx_state_selector *selector, int32_t *status_out);
/* Returns AIM_OK for any valid handle; absent catalog identity is reported with identity_record_present == 0 and
 * state_id/native_root == -1 while retaining the legacy WFX ordinal and density kind when known. */
AIM_API int32_t aim_wfn_get_wfx_state_identity(
    const aim_wfn *wfn, aim_wfx_state_identity *identity_out);

/* Load one explicitly selected state-specific 1-RDM from a four-component WFX as a density-only J^0 field.
 * This returns a distinct handle, never aim_wfn: its scalar output is J^0 = psi^dagger psi, formed from both
 * large and small components. wfx_state is a positive file-local <KRDM Block> ordinal; density_kind is the exact,
 * case-sensitive token in that block. There is no implicit first-block or occupation-only selection. The handle
 * retains that identity; source root/symmetry are reported only when the WFX contains matching COSCI provenance.
 * The direct field API provides rho and analytic Cartesian derivatives through order two. It does not supply the
 * relativistic kinetic operator, G/K, exchange, BIE energy, or source-solver energy. */
AIM_API aim_wfx_4c_density *aim_wfx_4c_density_load_state(
    const char *wfx_path, int32_t wfx_state, const char *density_kind, int32_t *status_out);
/* Load a 4c density while selecting its matching active 2-RDM independently. wfx_state is positive
 * and local to the KRDM sequence; pair_wfx_state is zero or a positive ordinal local to the K2RDM
 * sequence. Zero selects no stored K2RDM; ordinary determinant inference remains available when
 * the selected 1-RDM determines the pair. The legacy load_state API retains same-ordinal behavior. */
AIM_API aim_wfx_4c_density *aim_wfx_4c_density_load_state_pair(
    const char *wfx_path, int32_t wfx_state, const char *density_kind,
    int32_t pair_wfx_state, int32_t *status_out);
/* Resolve the exact catalog state in a WFX or AIM-H5 file on frame zero.
 * The matching electronic 1-RDM and 2-RDM have independent WFX ordinals.
 * An absent or ambiguous binding returns an error rather than selecting another
 * state. identity_out is optional and receives the selected identity on success. */
AIM_API aim_wfx_4c_density *aim_wfx_4c_density_load_state_identity(
    const char *path, const aim_wfx_state_selector *selector,
    aim_wfx_state_identity *identity_out, int32_t *status_out);
/* Choose the state used by project integration on frame zero. Honor the catalog's
 * explicit selected state when present. For legacy files without a selection,
 * prefer state 1 CI_UNRELAXED with an active 2-RDM, then state 1 ZVEC_RELAXED,
 * then state 1 CI_UNRELAXED, then the first block or explicit DHF occupations. */
AIM_API aim_wfx_4c_density *aim_wfx_4c_density_load_project_state(const char *path, int32_t *status_out);
AIM_API void aim_wfx_4c_density_destroy(aim_wfx_4c_density *density);
/* Borrow the charges of the real nuclear centres, in the same order as
 * aim_wfx_4c_density_as_source(). The array is valid for the handle lifetime. */
AIM_API int32_t aim_wfx_4c_density_get_real_nuclear_charges(
    const aim_wfx_4c_density *density, int32_t *n_centers_out, const double **charges_out);
/* The omitted repulsion among external point charges of a four-component density: as
 * aim_wfn_external_charge_self_energy (the roles are those of aim_wfn_center_role). */
AIM_API int32_t aim_wfx_4c_density_external_charge_self_energy(
    const aim_wfx_4c_density *density, double *energy_out, int32_t *n_external_out);
/* Return the catalog identity of the density actually loaded. Legacy selection
 * reports identity_record_present == 0 and retains the file ordinal and kind. */
AIM_API int32_t aim_wfx_4c_density_get_state_identity(
    const aim_wfx_4c_density *density, aim_wfx_state_identity *identity_out);
AIM_API int32_t aim_wfx_4c_density_get_state(
    const aim_wfx_4c_density *density,
    int32_t *wfx_state_out,
    char *density_kind_out,
    int32_t density_kind_capacity,
    int32_t *source_root_out,
    int32_t *source_symmetry_out,
    double *electron_count_out,
    double *rdm_trace_out);

/* Copy the selected state's spinor 1-RDM exactly as the loader read it: element (i, j) of the file's <Real Part> and
 * <Imag Part> goes to re_out[i * n + j] and im_out[i * n + j], with spinors in the file's order. n_spinors_out is
 * required and receives n. Pass both arrays NULL to query n; otherwise both are required, and capacity, the length of
 * each, must be at least n * n (AIM_ERR_RANGE if not). */
AIM_API int32_t aim_wfx_4c_density_get_rdm(
    const aim_wfx_4c_density *density,
    int32_t *n_spinors_out,
    int32_t capacity,
    double *re_out,  /* nullable together with im_out: [n * n] */
    double *im_out); /* nullable together with re_out: [n * n] */

AIM_API int32_t aim_wfx_4c_density_xc_info(
    const aim_wfx_4c_density *density,
    int32_t *xc_tier_out,
    double *trunc_residual_out,
    double *lambda_c_out);

AIM_API int32_t aim_wfx_4c_density_eval_pair_density(
    const aim_wfx_4c_density *density,
    aim_int n_pts,
    const double *r1_xyz_bohr,
    const double *r2_xyz_bohr,
    double *rho2_out,
    double *rho2_hartree_out,
    double *rho2_xc_out);

/* -------------------------------------------------------------------------
 * State checks: an exported state against the source program's own data
 * ------------------------------------------------------------------------- */
/* These functions compare arrays the caller supplies; reading the source program's files is the caller's task.
 * Complex matrices are row-major, with real and imaginary parts in separate arrays, and a modulus is hypot(re, im).
 * Each function returns AIM_OK whenever its inputs are valid, whatever the verdict, which is in the report; invalid
 * or non-finite inputs give AIM_ERR_ARG. */

/* The source matrix N is given in the WFX spinor order (n x n), */
#define AIM_STATE_NATIVE_SPINOR 1
/* or as a real (n/2) x (n/2) Kramers-pair matrix P, expanded to N(2p, 2q) = N(2p+1, 2q+1) = P(p, q)/2 and zero
 * elsewhere: spinors 2p and 2p+1 form pair p (a spin-free density summed over spin, as for MP2 with nz = 1). */
#define AIM_STATE_NATIVE_KRAMERS_PAIR 2

typedef struct aim_state_rdm_report {
    int32_t n_spinors;
    int32_t matches;                    /* max_abs_difference <= tolerance */
    int32_t control_supplied;
    int32_t control_rejected;           /* a control was supplied and its difference exceeds the tolerance */
    double  max_abs_difference;         /* max over i, j of |W(i,j) - N(i,j)| */
    double  control_max_abs_difference; /* the same for the control; 0 when none was supplied */
    double  wfx_hermiticity;            /* max over i, j of |W(i,j) - conj(W(j,i))| */
    double  native_hermiticity;         /* the same for N */
    double  wfx_trace_re, wfx_trace_im;
    double  native_trace_re, native_trace_im;
} aim_state_rdm_report;

/* Spinor 1-RDM check, for any route that exports one selected state (MP2, CCSDG, COSCI, LUCIAREL): compares the WFX
 * matrix W (n x n; from aim_wfx_4c_density_get_rdm, for instance) with the source program's matrix N, given in
 * native_form. An optional control, a deliberately wrong matrix in the same form, must be rejected. native_im and
 * control_im may be NULL for a real matrix and must be NULL in the Kramers-pair form; control_re NULL means no
 * control. tolerance must be positive. */
AIM_API int32_t aim_state_check_rdm(
    int32_t n_spinors,
    const double *wfx_re,
    const double *wfx_im,
    int32_t native_form,
    const double *native_re,
    const double *native_im,  /* nullable */
    const double *control_re, /* nullable */
    const double *control_im, /* nullable */
    double tolerance,
    aim_state_rdm_report *report_out);

typedef struct aim_state_spectral_report {
    int32_t n_negative_occupations;
    int32_t occupations_admissible; /* negative_occupation_l1 and -occupation_min are <= occupation_bound */
    int32_t within_bound;           /* residual_max and residual_frobenius <= residual_bound */
    int32_t n_negative_weights;
    double  occupation_min, occupation_max;
    double  negative_occupation_l1; /* minus the sum of the negative occupations */
    double  residual_max;           /* max over i, j of |R(i,j) - D(i,j)|, with R = V diag(occupations) V^H */
    double  residual_frobenius;     /* Frobenius norm of R - D */
    double  residual_bound;         /* 100 DBL_EPSILON n max(1, max over i, j of |D(i,j)|) */
    double  negative_weight_sum;    /* sum of the negative channel weights */
} aim_state_spectral_report;

/* Spectral check (COSCI): the recorded natural occupations and natural spinors must rebuild the source 1-RDM D
 * (n x n). V is n x n_support, row-major (V(i,k) at v[i * n_support + k]), with 1 <= n_support <= n. weights are the
 * signed channel weights (n_weights >= 0, NULL when n_weights is 0); their negative entries are counted and summed.
 * occupation_bound must be positive. */
AIM_API int32_t aim_state_check_spectral(
    int32_t n,
    int32_t n_support,
    const double *d_re,
    const double *d_im,
    const double *v_re,
    const double *v_im,
    const double *occupations,
    double occupation_bound,
    int32_t n_weights,
    const double *weights, /* nullable when n_weights is 0 */
    aim_state_spectral_report *report_out);

/* Tolerances of the SCF reference check. A scaled comparison of two numbers a and b has the value
 * |a - b| / (atol + rtol max(|a|, |b|)) and passes when the maximum of its values is <= 1. The fifth tolerance bounds
 * a relative Frobenius difference directly. The numbers in brackets are the published bounds, which a NULL pointer
 * selects; a tolerance that is supplied must be finite and positive. */
typedef struct aim_state_scf_tolerances {
    double occupation_atol, occupation_rtol; /* pair occupations (1e-13, 1e-13) */
    double energy_atol, energy_rtol;         /* pair energies (1e-10, 1e-12) */
    double rdm_relative_frobenius;           /* primitive 1-RDMs, large and small component each (1e-12) */
    double density_atol, density_rtol;       /* density at the probe points (2e-10, 2e-11) */
} aim_state_scf_tolerances;

/* Every difference is the WFX side minus the native side, and the report gives its absolute value. A "_scaled" field is
 * the maximum of the scaled differences described at aim_state_scf_tolerances. */
typedef struct aim_state_scf_report {
    int32_t n_pairs;
    int32_t n_probes;
    int32_t occupations_match;  /* occupation_max_scaled <= 1 */
    int32_t energies_match;     /* energy_max_scaled <= 1 */
    int32_t rdm_match;          /* large_relative_frobenius and small_relative_frobenius <= rdm_relative_frobenius */
    int32_t density_match;      /* density_max_scaled <= 1 */
    double  occupation_max_abs, occupation_max_scaled; /* over the pairs k: |WFX n_k - native n_k| */
    double  energy_max_abs, energy_max_scaled;         /* over the pairs k: |WFX energy - native energy| */
    double  large_max_abs;                             /* max over p, q of |D_WFX(p, q) - D_native(p, q)|, large */
    double  large_relative_frobenius;                  /* ||D_WFX - D_native||_F / max(1, ||D_WFX||_F, ||D_native||_F) */
    double  small_max_abs;                             /* the same two numbers for the small component */
    double  small_relative_frobenius;
    double  density_max_abs, density_max_scaled;       /* over the probes j: |rho_WFX(j) - rho_native(j)| */
    double  wfx_electrons, native_electrons;           /* the sums of the WFX and of the native pair occupations */
} aim_state_scf_report;

/* SCF reference check, for a Kramers-restricted four-component SCF reference exported as Kramers pairs: compares the
 * pair occupations, the pair energies, the spin-summed primitive 1-RDMs and the density at fixed probe points of the
 * WFX with those of the source program's own orbitals.
 *
 * n_large and n_small are the numbers of primitives of the large and the small component, one shared primitive basis
 * for both sides. The caller has already unfolded the source program's contracted orbitals onto the WFX primitives, so
 * that wfx_large and native_large (and wfx_small and native_small) have the same shape [n_pairs][n_prim][4] and refer
 * to the same primitives in the same order; large_values and small_values are the primitives themselves, evaluated at
 * the probe points, [n_probes][n_prim] (the caller fixes the points). This function does no unfolding and reads no
 * files. All arrays are row-major; the four numbers of a primitive are the quaternion components Q0 to Q3 of one pair.
 * The pairs are the electronic Kramers pairs, in the same order on both sides. Occupations are in electrons (2 for a
 * filled pair), so that they sum to the electron count.
 *
 * For each side and for each component the primitive 1-RDM is D(p, q) = sum over the pairs k of n_k times the sum over
 * c = 0..3 of Q[k][p][c] Q[k][q][c], with n_k the occupation of that side's pair k. It does not change when the
 * quaternion components of a pair are rotated by a phase, (Q0, Q1) and (Q2, Q3) each as a plane rotation by that
 * phase, so the arbitrary phase of each pair cannot make a correct export fail. The density at probe j is
 * rho(j) = sum over p, q of chi_L[j][p] D_L(p, q) chi_L[j][q] plus the same sum for the small component.
 *
 * tolerances is nullable: NULL selects the published bounds named in aim_state_scf_tolerances, which are, for the
 * occupations 1e-13 absolute and 1e-13 relative, for the energies 1e-10 absolute and 1e-12 relative, for the
 * primitive 1-RDM relative Frobenius difference 1e-12, and for the density 2e-10 absolute and 2e-11 relative. Each
 * scaled difference is |a - b| / (atol + rtol max(|a|, |b|)) and passes when its maximum is <= 1, with the comparison
 * done on the doubles themselves.
 *
 * Every sum runs in a fixed serial order (pairs, then primitives, then probes, each in ascending index), so repeated
 * calls agree bit for bit. Memory beyond the inputs is O(n_large + n_small + n_probes): the 1-RDMs are built one row at
 * a time. The function returns AIM_OK for valid input, whatever the verdicts, which are in the report; a null
 * pointer, a count below 1, a size that overflows, a non-finite input or an invalid tolerance gives AIM_ERR_ARG, and
 * a failed allocation AIM_ERR_NOMEM. */
AIM_API int32_t aim_state_check_scf(
    int32_t n_pairs,
    int32_t n_large,
    int32_t n_small,
    int32_t n_probes,
    const double *wfx_occupations,    /* [n_pairs] */
    const double *native_occupations, /* [n_pairs] */
    const double *wfx_energies,       /* [n_pairs] */
    const double *native_energies,    /* [n_pairs] */
    const double *wfx_large,          /* [n_pairs][n_large][4] */
    const double *native_large,       /* [n_pairs][n_large][4] */
    const double *wfx_small,          /* [n_pairs][n_small][4] */
    const double *native_small,       /* [n_pairs][n_small][4] */
    const double *large_values,       /* [n_probes][n_large] */
    const double *small_values,       /* [n_probes][n_small] */
    const aim_state_scf_tolerances *tolerances, /* nullable: the published bounds */
    aim_state_scf_report *report_out);

/* ---- The registry of candidate selector fields (First Principles page, section 9) -----------------------------------
 * A selector is the scalar field whose gradient flow defines the atoms. A candidate is scored by five marks:
 * M1 its boundary term is the one a deformation class of the axioms produces; M2 the regional kinetic and virial
 * energies close without anomaly; M3 it is nonnegative; M4 its basins partition space and are fixed by their peaks;
 * M5 charge may cross its boundary. A mark counts when it is shown to hold or does not apply to the field;
 * an open or failed mark does not count. Five marks: green (an admissible
 * selector); four: yellow (provisional: use it only with the failed mark reported on every result); three or fewer: red
 * (a diagnostic, never an atom definition). best_case_tier is the tier if every open mark were shown. The data is
 * site/first-principles/selectors.json and the table is generated from it; the functions evaluate no field. All
 * strings are static and owned by the library. */
enum { AIM_MARK_NO = 0, AIM_MARK_YES = 1, AIM_MARK_NA = 2, AIM_MARK_OPEN = 3 };
enum { AIM_TIER_RED = 0, AIM_TIER_YELLOW = 1, AIM_TIER_GREEN = 2 };

typedef struct aim_selector_info {
    const char *id;           /* short identifier, for example "rho" or "rho_u" */
    const char *alias;        /* the project's other name for the field, or "" */
    const char *field;        /* the field in words and symbols */
    const char *slice;        /* the slice it needs: "none", "named u" or "body frame" */
    int32_t     marks[5];     /* M1..M5: AIM_MARK_NO, _YES, _NA or _OPEN */
    int32_t     marks_met;    /* the number of marks equal to AIM_MARK_YES or AIM_MARK_NA */
    int32_t     tier;         /* AIM_TIER_GREEN, _YELLOW or _RED, from marks_met */
    int32_t     best_case_tier; /* the tier if every open mark were shown to hold */
    const char *verdict;      /* "admissible", "provisional", "diagnostic" or "open" */
    const char *note;         /* a remark, or "" */
} aim_selector_info;

AIM_API int32_t aim_selector_count(void);
/* Copy entry `index` (0 .. count-1) into *out. AIM_OK, or AIM_ERR_ARG for a null pointer or a bad index. */
AIM_API int32_t aim_selector_get(int32_t index, aim_selector_info *out);
/* The index of the entry with this id, or -1 if there is none. */
AIM_API int32_t aim_selector_find(const char *id);
/* The tier that five marks give under the rule above (a pure function of the marks), or AIM_ERR_ARG for null. */
AIM_API int32_t aim_selector_tier_of_marks(const int32_t marks[5]);

/* Export atom-centered primitives. Floating centers return AIM_ERR_UNSUPPORTED.
 * Wide-WFN holds real orbitals of Keith types 1..84. An imaginary coefficient,
 * higher Cartesian power, or EDF core density requires AIM-WFX-3.0. */
AIM_API int32_t aim_wfn_write_wide_wfn(const aim_wfn *wfn, const char *path);
AIM_API int32_t aim_wfn_write_wfx3(const aim_wfn *wfn, const char *path);

/* AIM-WFX-3.0 Electromagnetic Fields, Pulses, Frequency Response RDMs & Trajectory Frames */
enum aim_em_envelope {
    AIM_EM_ENV_STATIC      = 0,
    AIM_EM_ENV_CW          = 1, /* A * cos(omega*(t - t0) + phase) */
    AIM_EM_ENV_GAUSSIAN    = 2, /* A * exp(-0.5*((t - t0)/sigma)^2) * cos(...) */
    AIM_EM_ENV_SIN2        = 3, /* A * sin^2(pi*(t - t0)/dur) * cos(...) inside [t0, t0+dur] */
    AIM_EM_ENV_TRAPEZOIDAL = 4  /* 10% ramp-up, 80% flat-top, 10% ramp-down over [t0, t0+dur] */
};

typedef struct aim_em_pulse_mode {
    int32_t envelope;        /* enum aim_em_envelope */
    double  omega_au;
    double  damping_au;
    double  t0_au;
    double  duration_au;     /* sigma (GAUSSIAN) or full pulse width (SIN2 / TRAPEZOIDAL) */
    double  phase_rad;
    double  e_re[3];
    double  e_im[3];
    double  b_re[3];
    double  b_im[3];
    double  a_re[3];
    double  a_im[3];
} aim_em_pulse_mode;

/* A state with london_giao set and a nonzero bfield has London orbitals: each basis function carries the phase
 * exp(-(i/2) (B x (R - O)) . r) of its centre R, O the gauge origin (the origin of the frame without one), and its kinetic
 * energy is that of the mechanical momentum -i grad + (1/2) B x (r - O) (CONVENTIONS.md Section 4.12). aim_wfn_set_em_field
 * then takes the electron count and the orthonormality of the state from the London overlap and withholds its pair density. */
typedef struct aim_em_field_spec {
    double   efield[3];
    double   bfield[3];
    double   gauge_origin[3];
    int32_t  has_gauge_origin;
    double   vec_potential[3];
    int32_t  has_vec_potential;
    int32_t  london_giao;
    double   time_au;
    int32_t  time_step_index;
    int32_t  n_pulse_modes;
} aim_em_field_spec;

typedef struct aim_freq_response_meta {
    int32_t block_index;
    char    label[64];
    double  omega_au;
    double  damping_au;
    int32_t is_4c;
    int32_t dim;
} aim_freq_response_meta;

typedef struct aim_wfx_frame_meta {
    int32_t frame_index;
    int32_t time_step_index;
    double  time_au;
    int32_t has_nuclear_velocities;
    int32_t has_external_field;
} aim_wfx_frame_meta;

AIM_API int32_t aim_wfn_get_em_field(const aim_wfn *wfn, aim_em_field_spec *spec_out);
AIM_API int32_t aim_wfn_set_em_field(aim_wfn *wfn, const aim_em_field_spec *spec);
AIM_API int32_t aim_wfn_get_em_pulse_modes(
    const aim_wfn *wfn, int32_t *n_modes_out, int32_t capacity, aim_em_pulse_mode *modes_out);
AIM_API int32_t aim_wfn_set_em_pulse_modes(
    aim_wfn *wfn, int32_t n_modes, const aim_em_pulse_mode *modes);

AIM_API int32_t aim_wfx_4c_density_get_em_field(
    const aim_wfx_4c_density *density, aim_em_field_spec *spec_out);
AIM_API int32_t aim_wfx_4c_density_get_em_pulse_modes(
    const aim_wfx_4c_density *density, int32_t *n_modes_out, int32_t capacity, aim_em_pulse_mode *modes_out);

AIM_API int32_t aim_em_field_eval_point(
    const aim_em_field_spec *spec,
    int32_t n_modes,
    const aim_em_pulse_mode *modes,
    double time_au,
    const double xyz_bohr[3],
    double e_out3[3],
    double b_out3[3],
    double a_out3[3]);

AIM_API int32_t aim_wfn_freq_response_1rdm_count(const aim_wfn *wfn);
AIM_API int32_t aim_wfn_get_freq_response_1rdm(
    const aim_wfn *wfn, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out);
AIM_API int32_t aim_wfn_freq_response_2rdm_count(const aim_wfn *wfn);
AIM_API int32_t aim_wfn_get_freq_response_2rdm(
    const aim_wfn *wfn, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out);

AIM_API int32_t aim_wfx_4c_density_freq_response_1rdm_count(const aim_wfx_4c_density *density);
AIM_API int32_t aim_wfx_4c_density_get_freq_response_1rdm(
    const aim_wfx_4c_density *density, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out);
AIM_API int32_t aim_wfx_4c_density_freq_response_2rdm_count(const aim_wfx_4c_density *density);
AIM_API int32_t aim_wfx_4c_density_get_freq_response_2rdm(
    const aim_wfx_4c_density *density, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out);

AIM_API int32_t aim_wfx_frame_count(const char *wfx_path, int32_t *status_out);
AIM_API aim_wfn *aim_wfx_load_frame(
    const char *wfx_path, int32_t frame_index, aim_wfx_frame_meta *meta_out, int32_t *status_out);
AIM_API int32_t aim_wfn_get_frame_meta(
    const aim_wfn *wfn, aim_wfx_frame_meta *meta_out, double *vel_out3n);
AIM_API int32_t aim_wfn_set_nuclear_velocities(aim_wfn *wfn, const double *vel_3n);
AIM_API int32_t aim_wfx_4c_frame_count(const char *wfx_path, int32_t *status_out);
AIM_API aim_wfx_4c_density *aim_wfx_4c_load_frame(
    const char *wfx_path, int32_t frame_index, int32_t wfx_state, const char *density_kind,
    aim_wfx_frame_meta *meta_out, int32_t *status_out);
/* Create a scalar WFX trajectory or append a complete scalar frame. An existing standalone WFX is
 * frame zero. Nuclear coordinates, orbital count and occupations may vary. Nuclear charges and
 * ordered primitive center indices, Cartesian powers and exponents must match frame zero
 * (AIM_ERR_ARG for a mismatch). A failed append preserves the previous file. */
AIM_API int32_t aim_wfx_append_frame(
    const char *wfx_path, const aim_wfn *frame_wfn, const aim_wfx_frame_meta *meta);

AIM_API int32_t aim_wfn_nao(const aim_wfn *wfn);
AIM_API int32_t aim_wfn_natoms(const aim_wfn *wfn);

/* The speed of light, in atomic units, that the state is evaluated with: the value that the state declares (the second
 * field of <Relativistic Hamiltonian>, <Speed of Light au>, /system/c_au of an aimh5, or a model c of aim's own
 * calculation) and AIM_C_AU for one that declares none. 0.0 for a NULL handle. Never replaced by AIM_C_AU inside aim
 * when the state declares another value (CONVENTIONS.md Section 3.2). */
AIM_API double aim_wfn_speed_of_light(const aim_wfn *wfn);

/* The speed of light that a wavefunction file declares, for a program that tells its user which value is assumed.
 * wfx_path is a .wfx, an .aimh5 (which always records /system/c_au) or a .json container. relativistic_out: 1 if the
 * file has spinor (two- or four-component) blocks. declared_out: 1 if it states c (the second field of
 * <Relativistic Hamiltonian>, <Speed of Light au>, or the aimh5 record), 0 if aim substitutes AIM_C_AU. c_au_out: the
 * value aim evaluates the file with. Any output may be NULL. AIM_OK, AIM_ERR_ARG, AIM_ERR_IO, AIM_ERR_PARSE (a
 * declaration that is not a positive number or contradicts another, as when loading). */
AIM_API int32_t aim_wfx_speed_of_light(
    const char *wfx_path, int32_t *relativistic_out, int32_t *declared_out, double *c_au_out);
AIM_API double  aim_wfn_nelec(const aim_wfn *wfn);

/* Whether the pair density of the handle is unavailable, and why: 1 when it is (every BIE request then returns
 * AIM_ERR_UNSUPPORTED), 0 when the handle carries a pair density, or needs none (one electron). reason_out (nullable)
 * receives a short name when the loader knows one, "" otherwise. For a one-electron state the pair channel is exact only
 * for a one-electron Hamiltonian with no exchange-correlation functional and an all-electron potential: the loader names
 * exchange_correlation_functional (a declared functional other than Hartree-Fock, or a Kohn-Sham model),
 * pseudopotential (<AIM Potential Family> other than ALL or GHOST), effective_core_potential (an <EDF> core or an ECP
 * label) and declared_by_host (<AIM Pair Density Unavailable>), CONVENTIONS 4.2. Negative on a null handle. */
AIM_API int32_t aim_wfn_pair_density_unavailable(const aim_wfn *wfn, char *reason_out, size_t cap);
AIM_API void    aim_wfn_destroy(aim_wfn *wfn);

/* ---- Foreign-format import: the Molden reader (CONVENTIONS.md, "Molden Import and Its Convention Guard") -------------------
 * A Molden file holds the basis shells, the orbitals and their occupations, and nothing of the method, the charge or the
 * multiplicity. The import turns it into the raw Cartesian-primitive handle that a WFX file gives, with the spin labels of
 * its Alpha and Beta orbitals, the contracted-shell archive, and a record of what it did (aim_import_record).
 * Supported: [Atoms] (AU or Angs), [GTO] with s, p, d, f, g, h and sp shells, [MO] with Sym=, Ene=, Spin= and Occup=
 * (restricted, unrestricted and natural-orbital files), and the shell-type keywords [5D], [5D7F], [5D10F], [7F], [9G]
 * and the explicit [6D], [10F], [15G] (a keyword that is absent means Cartesian d, f and g, as the format says). The h
 * shell is spherical when [9G] is given. The orbitals are first read in the convention of the format's page (normalized
 * contracted functions, Cartesian d, f, g in the order listed there, spherical functions in the order m = 0, +1, -1, +2, -2,
 * ... with no sign change). If their overlap matrix is not the unit matrix (largest deviation above 1e-6), the
 * convention guard tries the listed variants of the normalization, of the Cartesian order and of the spherical signs
 * (CONVENTIONS.md lists them, and which of them a real exporter file has verified), over every orbital of the file,
 * virtual ones included. It takes the variant that restores orthonormality when exactly one density results; when none
 * does, or several give different densities, the file is refused by name.
 * Refused by name (aim_last_error_detail begins "molden refused [<code>]"): ecp_section, ecp_charge_column,
 * ecp_core_basis (a [Pseudo], [Core] or [Nval] section, an [Atoms] charge column that differs from the element's, an atom of
 * Z >= 3 whose basis has no s function tight enough for its 1s core), charge_out_of_range, non_integer_electrons,
 * sto_basis, unsupported_shell, cartesian_h, missing_section, ao_count, orthonormality, ambiguous_convention,
 * declaration_refused. */
#define AIM_IMPORT_TEXT_CAP 128

/* What an import did. present is 0 for a handle that did not come from a foreign format (every other field is then zero or
 * empty). The record is kept in the WFX (<AIM Import Record>) and AIM-H5 (/system/import_record) the import writes. */
typedef struct aim_import_record {
    int32_t present;
    char    source_format[24];   /* "molden" */
    char    program[64];         /* the exporter the file names ([Program] or a recognized title line); "" if it names none */
    char    dialect[24];         /* "standard": the format's own convention; "variant": another convention of the guard's list */
    char    normalization[AIM_IMPORT_TEXT_CAP]; /* primitives=normalized|unnormalized contraction=unit|as-given cartesian=unit|axial|unity */
    char    ordering[AIM_IMPORT_TEXT_CAP];      /* e.g. "cartesian d,f,g=molden,molden,molden spherical signs=molden" */
    double  ortho_error_before;  /* eps_ovlp of the standard convention: max |<i|j> - delta_ij| over the orbitals of each spin */
    double  ortho_error_after;   /* eps_ovlp of the convention used (equal to ortho_error_before when dialect is standard) */
    int32_t repaired;            /* 1 when the convention used is not the standard one */
    double  implied_charge;      /* sum of the nuclear charges minus the sum of the occupations */
    int32_t n_orbitals_file;     /* orbitals in the file, occupied or not */
    int32_t declared_determinant;/* 1: the caller declared the state a single Hartree-Fock determinant and the occupations are
                                  * integers: the pair density is that determinant's ("pair density from a user-declared single
                                  * determinant"); 0: the file names no method and the pair density is unavailable */
} aim_import_record;

enum aim_molden_declaration {
    AIM_MOLDEN_DECLARE_NONE = 0, /* the pair density of the state is unavailable (reason molden_no_method_record) */
    AIM_MOLDEN_DECLARE_HF   = 1  /* the state is one Hartree-Fock determinant: closed shell (occupations 0 and 2, at most one 1)
                                  * or spin-labelled (Alpha and Beta orbitals, occupations 0 and 1). Anything else, fractional
                                  * occupations included, is refused with AIM_ERR_UNSUPPORTED (declaration_refused) */
};

typedef struct aim_molden_options {
    int32_t declare_determinant; /* enum aim_molden_declaration */
} aim_molden_options;

/* 1 when the file is a Molden file: its name ends in .molden or .molden.input (any case), or its first non-blank line is
 * [Molden Format]. 0 for anything else, a missing file included. The test reads at most the first kilobyte. */
AIM_API int32_t aim_is_molden_file(const char *path);

/* Read a Molden file and write the AIM-WFX-3.0 file that aim_wfn_load_file reads from it (the same text that every
 * command that takes a .molden path works on). options may be NULL (no declaration). record_out (nullable) receives the
 * import record. AIM_OK, or AIM_ERR_ARG, AIM_ERR_IO, AIM_ERR_PARSE, AIM_ERR_UNSUPPORTED (refused by name: see above). */
AIM_API int32_t aim_molden_to_wfx(
    const char *molden_path, const char *wfx_path, const aim_molden_options *options, aim_import_record *record_out);

/* The record of the import that made the handle (from a .molden, or a WFX or AIM-H5 that the import wrote). AIM_OK with
 * present 0 for a handle that has none; AIM_ERR_ARG for a null argument. */
AIM_API int32_t aim_wfn_get_import_record(const aim_wfn *wfn, aim_import_record *record_out);

/* Flexible .xyz Parser (0, 1, 2, or arbitrary comment/header lines; Angstrom default or Bohr keyword) */
typedef struct aim_xyz_geometry {
    char    title[256];
    int32_t n_atoms;
    int32_t net_charge;
    int32_t multiplicity;      /* 0 when unspecified; use the lowest spin compatible with the electron count */
    int32_t units_were_bohr;
    int32_t n_header_lines;
    double *atomic_Z;         /* [n_atoms] */
    double *nuclear_mass_au;  /* [n_atoms], H/D/T nuclear mass, zero for ghost, NaN for unspecified heavier isotope */
    double *atom_xyz_bohr;    /* [3 * n_atoms] */
} aim_xyz_geometry;

AIM_API void aim_xyz_geometry_free(aim_xyz_geometry *g);
AIM_API int32_t aim_xyz_parse_buffer(
    const char *buf,
    size_t len,
    int32_t frame_index,
    aim_xyz_geometry *out);
AIM_API int32_t aim_xyz_parse_file(
    const char *path,
    int32_t frame_index,
    aim_xyz_geometry *out);
AIM_API aim_wfn *aim_wfn_from_xyz_file(
    aim_ctx *ctx,
    const char *xyz_path,
    int32_t charge_override_opt,
    int32_t has_charge_override,
    int32_t mult_override,
    double *scf_energy_out,
    int32_t *status_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_WFN_H */

/* include/aim/ints.h */
/*
 * aim/ints.h — Analytical McMurchie-Davidson 1e/2e/3c/DF integrals & external providers
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_INTS_H
#define AIM_INTS_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 4. Native Analytical McMurchie-Davidson 1e & 2e Molecular Integrals
 * ------------------------------------------------------------------------- */
AIM_API int32_t aim_md_int1e(
    const aim_wfn *wfn,
    double *S_out,     /* [nao * nao] nullable */
    double *T_out,     /* [nao * nao] nullable */
    double *Vnuc_out); /* [nao * nao] nullable */

AIM_API int32_t aim_md_int2e_full(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double *eri_out);  /* [nao * nao * nao * nao] chemists' (mu nu | kappa lambda) */

/* Shell-based integral handle. AOs sharing a centre, an angular momentum and an exponent list form a shell; the
 * handle holds the Hermite expansion of every primitive pair (memory O(nao^2)) and is read-only after creation, so
 * one handle may serve concurrent calls. Returns NULL for l > AIM_MAX_ANGULAR_MOMENTUM or on allocation failure. */
typedef struct aim_ints aim_ints;

/* Screening threshold tau (hartree). A shell quartet is skipped when its Cauchy-Schwarz bound Q_ab Q_cd (J/K builds:
 * times the largest density element it multiplies) is below tau, and primitive quartets are skipped whose bounds sum
 * to less than tau per integral. For the dense integrals every element is therefore within about 2 tau of the
 * unscreened one, up to rounding. tau = 0 skips nothing. */
#define AIM_INTS_TAU_DEFAULT 1e-13

typedef struct aim_ints_stats {
    int64_t n_quartets;       /* unique shell quartets (J/K: summed over batches, same count) */
    int64_t n_screened;       /* shell quartets skipped */
    int64_t n_prim_screened;  /* primitive quartets skipped inside evaluated shell quartets */
    double  screened_bound;   /* largest bound of any skipped shell quartet */
    char    provider[40];     /* who computed the integrals: "internal" or "name version" */
} aim_ints_stats;

AIM_API aim_ints *aim_ints_create(const aim_wfn *wfn);
AIM_API void        aim_ints_destroy(aim_ints *ints);
AIM_API int32_t     aim_ints_nao(const aim_ints *ints);
AIM_API int32_t     aim_ints_nshells(const aim_ints *ints);

/* ao_out: nullable [nfunc] AO indices of the shell (not necessarily contiguous) */
AIM_API int32_t aim_ints_shell(
    const aim_ints *ints,
    int32_t shell,
    int32_t *l_out,
    int32_t *nfunc_out,
    int32_t *nprim_out,
    int32_t *ao_out);

/* Q_out[nshells * nshells]: |(ab|cd)| <= Q[a,b] Q[c,d] for all functions of the shells */
AIM_API int32_t aim_ints_schwarz(const aim_ints *ints, double *Q_out);

/* All integrals, eri_out[nao^4], threaded through ctx; results are bit-identical for any thread count */
AIM_API int32_t aim_ints_eri_dense(
    aim_ctx *ctx,
    const aim_ints *ints,
    double tau,
    double *eri_out,
    aim_ints_stats *stats_out /* nullable */);

/* Direct builds, without a nao^4 array for the caller: J[d][mn] = sum_kl (mn|kl) D[d][kl], K[d][mn] = sum_kl (mk|nl) D[d][kl]
 * for n_dm densities, row-major [n_dm * nao * nao], D not necessarily symmetric. Screening uses the density elements a
 * quartet multiplies; tau bounds each skipped quartet, so the error of an element of J or K is a sum of such terms.
 * Bit-identical for any thread count. Memory: threads x (2 n_dm nao^2 + one quartet) beyond the handle, and the store below.
 *
 * With tau = 0 every canonical shell quartet is evaluated whatever the density, so the handle keeps the blocks of the
 * quartets once it has seen two such builds (the second evaluates and keeps them) and the builds that follow only digest
 * them: the same bits as the builds that evaluate, for any thread count. The store is the handle's own memory, at most
 * 2 GiB (about 215 AOs), freed with the handle; a handle whose blocks do not fit, or that cannot allocate them, evaluates
 * every build as before. A build with tau > 0 evaluates and never reads the store. */
AIM_API int32_t aim_ints_jk(
    aim_ctx *ctx,
    const aim_ints *ints,
    int32_t n_dm,
    const double *D,
    double tau,
    double *J_out,                  /* nullable */
    double *K_out,                  /* nullable */
    aim_ints_stats *stats_out);   /* nullable */

/* Two- and three-centre Coulomb integrals over an auxiliary basis supplied by the caller (any aim_wfn, turned
 * into a handle with aim_ints_create): V_out[naux * naux] = (P|Q), out[nao * nao * naux] = (mn|P). Unscreened. */
AIM_API int32_t aim_ints_2c(const aim_ints *aux, double *V_out);
AIM_API int32_t aim_ints_3c(aim_ctx *ctx, const aim_ints *orb, const aim_ints *aux, double *out);

/* Density fitting in the Coulomb metric, (mn|kl) ~ sum_Q B[mn Q] B[kl Q]. The metric, scaled to unit diagonal, is
 * factorised by pivoted Cholesky; auxiliary functions whose pivot does not exceed lindep (> 0) are dropped as
 * linearly dependent and counted. The fitting error is measured exactly: residual r_mn = (mn|mn) - sum_Q B[mn Q]^2
 * (>= 0 up to rounding) bounds every element, |(mn|kl) - fit| <= sqrt(r_mn r_kl) <= max_residual.
 * Memory: nao^2 naux doubles. */
#define AIM_DF_LINDEP_DEFAULT 1e-12

typedef struct aim_df aim_df;

typedef struct aim_df_report {
    int32_t n_aux;                  /* auxiliary functions supplied */
    int32_t n_fit;                  /* kept; n_aux - n_fit were dropped as linearly dependent */
    double  smallest_pivot;         /* smallest kept pivot of the unit-diagonal metric */
    double  largest_dropped_pivot;  /* 0 if none was dropped */
    double  max_residual;           /* hartree */
    double  min_residual;           /* negative values show the rounding level */
} aim_df_report;

AIM_API aim_df *aim_df_create(
    aim_ctx *ctx,
    const aim_ints *orb,
    const aim_ints *aux,
    double lindep,
    aim_df_report *report_out /* nullable */);
AIM_API void    aim_df_destroy(aim_df *df);
AIM_API int32_t aim_df_residual(const aim_df *df, double *residual_out /* [nao * nao] */);
/* as aim_ints_jk, with the fitted integrals */
AIM_API int32_t aim_df_jk(
    aim_ctx *ctx,
    const aim_df *df,
    int32_t n_dm,
    const double *D,
    double *J_out,   /* nullable */
    double *K_out);  /* nullable */

/* The Boys function as the engine evaluates it: F_out[m_max + 1] = F_0..F_m_max(T), T >= 0, for m_max up to four
 * times the largest l in the handle, to better than 1e-14 relative (table with a bounded Taylor remainder below
 * T = 36, erf and upward recursion above). */
AIM_API int32_t aim_ints_boys(const aim_ints *ints, int32_t m_max, double T, double *F_out);

/* S, T and V_ne (each [nao * nao], nullable) from the handle's provider. V_ne is the attraction of the nuclear
 * charge model the wavefunction declared: Z/r for a point nucleus, Z erf(sqrt(zeta) r)/r for a Gaussian one. */
AIM_API int32_t aim_ints_int1e(const aim_ints *ints, double *S_out, double *T_out, double *Vnuc_out);

/* Optional external providers of the shell integrals. The internal engine is the default and the reference; a
 * provider is used only by a handle created with aim_ints_create_with_provider, and never as a fallback. The
 * library links none: a provider is a table of functions, filled by the caller or by the init symbol of a shared
 * library loaded explicitly with aim_ints_provider_load. Handles with a provider serve int1e, eri_shells,
 * schwarz, eri_dense and jk (shell-level screening only). Boys tables, two-/three-centre integrals and density fitting
 * are internal and refuse such handles.
 *
 * Contract. Function f of a shell is sum_k sum_c weights[(k * nfunc + f) * ncart + c] x^lx y^ly z^lz
 * exp(-exponents[k] r^2), r from center, ncart = (l+1)(l+2)/2 monomials with lx descending, then ly descending; all
 * normalisation is in the weights. A libcint shell must have l <= 8, nfunc <= 64, and nprim <= libcint's NPRIM_MAX;
 * it refuses a function whose weights cannot be factored into one radial contraction and one angular combination.
 * Integral blocks are row-major in shell function order: pair_1e writes [na * nb]
 * blocks (nullable), eri_shells writes (ab|cd) into [na * nb * nc * nd]. Both must be callable concurrently on one
 * state and deterministic, and return AIM_OK or an error code. create returns NULL and sets *status on failure;
 * the views are valid only during the call. The ABI carries point nuclear charges only, so a wavefunction that
 * declares Gaussian nuclei (aim_wfn_set_nuclear_gaussian_exponents) is refused with AIM_ERR_UNSUPPORTED; the internal
 * engine, whose handles from aim_ints_create follow the declared model, evaluates its nuclear attraction. */
#define AIM_INTS_PROVIDER_ABI 1u

typedef struct aim_ints_shell_view {
    int32_t       l, nfunc, nprim;
    double        center[3];
    const double *exponents;   /* [nprim] */
    const double *weights;     /* [nprim * nfunc * ncart] */
} aim_ints_shell_view;

typedef struct aim_ints_provider {
    uint32_t    abi_version;   /* AIM_INTS_PROVIDER_ABI */
    const char *name;
    const char *version;
    void *(*create)(int32_t n_shells, const aim_ints_shell_view *shells, int32_t n_atoms, const double *atomic_Z,
                    const double *atom_xyz, int32_t *status);
    void (*destroy)(void *state);
    int32_t (*pair_1e)(const void *state, int32_t a, int32_t b, double *S, double *T, double *Vnuc);
    int32_t (*eri_shells)(const void *state, int32_t a, int32_t b, int32_t c, int32_t d, double *out);
} aim_ints_provider;

typedef int32_t (*aim_ints_provider_init_fn)(aim_ints_provider *provider_out);
typedef struct aim_ints_provider_dso aim_ints_provider_dso;

/* init_symbol NULL: "aim_ints_provider_init". Unload only after every handle using the provider is destroyed. */
AIM_API aim_ints_provider_dso *aim_ints_provider_load(
    const char *dso_path,
    const char *init_symbol,
    aim_ints_provider *provider_out,
    int32_t *status_out);
AIM_API void aim_ints_provider_unload(aim_ints_provider_dso *dso);

AIM_API aim_ints *aim_ints_create_with_provider(
    const aim_wfn *wfn,
    const aim_ints_provider *provider,
    int32_t *status_out /* nullable */);
AIM_API const char *aim_ints_provider_name(const aim_ints *ints);

/* Experimental preview for 0.0.4. As aim_wfn_run_scf, with one explicit provider handle used for overlap, core integrals, and every
 * direct J/K build in the same solve. The provider ABI supports point nuclei only. No global provider
 * state or implicit fallback is used; the returned wavefunction owns its ordinary native basis data.
 * The Newton solve is outside the stable normal-entry qualification. */
AIM_API aim_wfn *aim_wfn_run_scf_with_provider(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    int32_t multiplicity,
    const aim_ints_provider *provider,
    aim_scf_solve_report *report_out);

/* (ab|cd) of one shell quartet, row-major out[na * nb * nc * nd] in the AO order of aim_ints_shell */
AIM_API int32_t aim_ints_eri_shells(
    const aim_ints *ints,
    int32_t a,
    int32_t b,
    int32_t c,
    int32_t d,
    double *out);

/* Scoured Operator Inventory (McMurchie-Davidson, libcint, libint2, gen1int) & Energy Recomputation */
typedef struct aim_int_operator_info {
    const char *id;
    const char *category;
    int32_t     components;
    const char *formula;
    int32_t     in_internal_md;
    int32_t     in_libcint;
    int32_t     in_libint2;
    int32_t     in_gen1int;
} aim_int_operator_info;

AIM_API int32_t aim_ints_operator_count(void);
AIM_API int32_t aim_ints_operator_get(int32_t index, aim_int_operator_info *out);

AIM_API int32_t aim_md_int1e_multipole(
    const aim_wfn *wfn,
    const double origin[3],
    int32_t max_order,
    double *dipole3_out,
    double *quad6_out);

/* Molecular charge dipole in e bohr for an all-electron AO density, including
 * the point nuclear charges. A null origin selects the Cartesian origin.
 * EDF cores and complex orbitals with magnetic London phases are unsupported. */
AIM_API int32_t aim_md_molecular_dipole(
    const aim_wfn *wfn, const double origin[3], double dipole_out[3]);

AIM_API int32_t aim_md_int1e_momentum(
    const aim_wfn *wfn,
    const double origin[3],
    double *lin_mom3_out,
    double *ang_mom3_out);

AIM_API int32_t aim_md_int1e_rel_scalar(
    const aim_wfn *wfn,
    double *mass_vel_out,
    double *darwin_out);

typedef struct aim_energy_breakdown {
    double e_kinetic;
    double e_Vnuc;
    double e_1e;
    double e_coulomb_J;
    double e_xc_or_K;
    double e_2e;
    double e_Vnn;
    double e_total;
    double e_mvd_rel_corr;
    char   provider[40];
    double e_uniform_electric; /* -E dot mu, total electronic and nuclear dipole about the coordinate origin */
    double e_external_charge_self; /* repulsion among external point charges, signed: NOT in e_Vnn or e_total (aim_wfn_center_role) */
    int32_t n_external_charges;    /* centres with charge and no function centred on them */
    /* A Kohn-Sham model handle (aim_wfn_set_ks_definition, aim/ks_dft.h): e_coulomb_J is J, e_xc_or_K the exact exchange
     * of the orbitals times the exact-exchange coefficient, e_2e their sum (the host's two_electron term), and the
     * semilocal exchange-correlation energy below, by atom-centred quadrature, is in e_total. NaN for any other handle. */
    double e_xc_semilocal;         /* hartree, on the central adaptive multicentre rule at a hundredth of quad.tol */
    double e_xc_semilocal_error;   /* hartree, that value minus the one on the rule at quad.tol: the quadrature's own estimate of its error */
} aim_energy_breakdown;

/* e_Vnn is the repulsion of the nuclei with each other and with the external point charges; the repulsion among
 * the external point charges themselves is not part of the Hamiltonian the host solved and is reported apart, as
 * e_external_charge_self (CONVENTIONS.md 4.2).
 * AIM_ERR_UNSUPPORTED is not always empty-handed, because a host's energy manifest is compared with the terms that
 * are determined (aim_h5_audit_native_terms): with the pair density unavailable (a Kohn-Sham state) e_kinetic, e_Vnuc,
 * e_1e (the one-electron energy of the density), e_Vnn and the external-charge self-energy are set, and e_coulomb_J,
 * e_xc_or_K, e_2e, e_total, e_mvd_rel_corr and e_uniform_electric are NaN; with an effective-core density, a magnetic
 * field or vector potential, or no density matrix, only e_Vnn and the external-charge self-energy are set and the
 * rest is NaN. Any other return leaves out zeroed or unspecified. */
AIM_API int32_t aim_recompute_total_energy(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_ints *ints_opt,  /* nullable, matching AO basis and nuclear geometry/charges */
    aim_energy_breakdown *out);

/* -------------------------------------------------------------------------
 * Two-Tier Analytical Gaussian Density Fitting (CONVENTIONS.md Section 2.2)
 *   Tier 1a: Charge- and dipole-constrained Coulomb-metric fit of rho & W^xc
 *            spectral modes for O(N_aux) Boys-Hermite Punctured-Maxwell BIE
 *            with aim_df Cauchy-Schwarz bounds.
 *   Tier 1b: Charge-constrained H^1 Sobolev fit for C^infinity order-0..6
 *            local density jets (IAS / flow / cartoon scenes).
 *   Tier 2 : Overlap-whitened PSD low-rank auxiliary 1-RDM (tilde Gamma >= 0)
 *            for G >= 0, K, J, and 4c spinor/Gaunt/Breit current channels.
 * ------------------------------------------------------------------------- */
typedef struct aim_gaussian_df_options {
    int32_t max_l_aux;          /* max auxiliary L (0..6; <=0 selects 6 unless max_l_aux_explicit) */
    int32_t disable_tier2;      /* 0 = build Tier-2 whitened PSD 1-RDM, 1 = Tier-1 only */
    int32_t validate_samples;   /* validation sample points (<=0 selects 48) */
    double  aux_lindep;         /* atomic pivoted-Cholesky threshold for AutoAux (<=0 selects 1e-7, <1) */
    double  metric_lindep;      /* spectral rank cutoff for V and M^(H1) (<=0 selects 1e-11, <1) */
    double  sobolev_tau_bohr2;  /* H^1 gradient weight tau in S + 2*tau*T (<=0 selects 0.25) */
    double  xc_eig_tol;         /* spectral compression cutoff on W^xc (<=0 selects 1e-10, <1) */
    double  tier2_occ_tol;      /* PSD occupation cutoff relative to max occ (<=0 selects 1e-10, <1) */
    int32_t max_l_aux_explicit; /* 1 = honor max_l_aux == 0 (s-only) instead of defaulting 0 -> 6 */
} aim_gaussian_df_options;

typedef struct aim_gaussian_df_report {
    int32_t used_host_aux;
    int32_t is_four_component;
    int32_t n_centers;
    int32_t n_aux_shells;
    int32_t n_aux_funcs;
    int32_t n_coulomb_fit;
    int32_t n_sobolev_fit;
    int32_t n_xc_input_modes;
    int32_t n_xc_compressed_modes;
    int32_t n_tier2_modes;
    int32_t n_validate_pts;
    int32_t n_extra_rhs;
    double  charge_exact;
    double  charge_coulomb_fit;
    double  charge_sobolev_fit;
    double  dipole_exact[3];
    double  dipole_coulomb_fit[3];
    double  coulomb_self_exact_ha;
    double  coulomb_self_fit_ha;
    double  coulomb_residual_ha;
    double  schwarz_max_pair_diag_ha;
    double  sobolev_h1_residual;
    double  tier2_trace;
    double  tier2_kinetic_residual_ha;
    double  sample_max_err_rho;
    double  sample_max_err_grad;
    double  sample_max_err_hess;
} aim_gaussian_df_report;

AIM_API void aim_gaussian_df_options_default(aim_gaussian_df_options *options);

AIM_API aim_gaussian_df *aim_gaussian_df_build_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_wfn *host_aux_opt,
    const aim_gaussian_df_options *options_opt,
    aim_gaussian_df_report *report_out_opt,
    int32_t *status_out_opt);

AIM_API aim_gaussian_df *aim_gaussian_df_build_4c(
    aim_ctx *ctx,
    const aim_wfx_4c_density *d4,
    const aim_wfn *host_aux_opt,
    const aim_gaussian_df_options *options_opt,
    aim_gaussian_df_report *report_out_opt,
    int32_t *status_out_opt);

AIM_API void aim_gaussian_df_destroy(aim_gaussian_df *gdf);

AIM_API int32_t aim_gaussian_df_fit_extra_density(
    aim_ctx *ctx,
    aim_gaussian_df *gdf,
    const aim_wfn *orb_wfn,
    const double *dm_ao_sym,
    int32_t constrain_charge,
    double target_charge,
    double *c_coulomb_out,
    double *c_sobolev_out);

AIM_API int32_t aim_gaussian_df_eval_jet(
    const aim_gaussian_df *gdf,
    const double xyz[3],
    int32_t order,
    double *jet_out);

AIM_API int32_t aim_gaussian_df_eval_batch(
    aim_ctx *ctx,
    const aim_gaussian_df *gdf,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    int32_t compute_kinetic,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *g_kin_out,
    double *k_kin_out);

AIM_API int32_t aim_gaussian_df_eval_maxwell(
    const aim_gaussian_df *gdf,
    const double pt[3],
    int32_t punctured_atom_A,
    double *phi_tot_out,
    double *E_tot_out3,
    double *phi_e_out,
    double *E_e_out3,
    double *u_bie_out);

AIM_API int32_t aim_gaussian_df_eval_4c_current(
    const aim_gaussian_df *gdf,
    const double pt[3],
    double j_vec_out3[3],
    double vec_pot_out3[3]);

AIM_API const aim_wfn *aim_gaussian_df_cartoon_wfn(
    const aim_gaussian_df *gdf);

AIM_API const aim_wfn *aim_gaussian_df_aux_wfn(
    const aim_gaussian_df *gdf);

AIM_API int32_t aim_gaussian_df_get_report(
    const aim_gaussian_df *gdf,
    aim_gaussian_df_report *report_out);

AIM_API int32_t aim_ctx_set_df_options(
    aim_ctx *ctx,
    const aim_gaussian_df_options *options_opt);

AIM_API int32_t aim_ctx_get_df_options(
    const aim_ctx *ctx,
    aim_gaussian_df_options *options_out);

AIM_API int32_t aim_gaussian_df_get_options(
    const aim_gaussian_df *gdf,
    aim_gaussian_df_options *options_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_INTS_H */

/* include/aim/jet.h */
/*
 * aim/jet.h — Analytical AO & density jets (orders 0..64) and batch evaluators
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_JET_H
#define AIM_JET_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 5. Analytic Density, Gradient, Hessian, Kinetic (G, K), & Lagrangian Jets
 * ------------------------------------------------------------------------- */
/* Every basis function and its derivatives at one point, to order deriv_order = 0 .. AIM_AO_JET_MAX_ORDER:
 * ao_out[comp * nao + mu] for comp < AIM_AO_JET_NCOMP(deriv_order), nao = aim_wfn_nao(wfn). Components are ordered
 * by total order, then by the power of d/dx descending, then of d/dy descending (value; x, y, z; xx, xy, xz, yy, yz,
 * zz; xxx, xxy, xxz, ...): component (lx, ly, lz) is AIM_AO_JET_INDEX(lx, ly, lz) (CONVENTIONS.md Section 4.5).
 * The components of orders 0 to 2 are computed as for deriv_order 2 whatever the order asked for (the same bits under
 * the floating-point model of Section 4.6). This function makes no precision
 * judgment: AIM_OK says nothing about how many digits survive where terms cancel (aim_eval_density_jet judges the
 * density's derivatives). AIM_ERR_ARG, with nothing written, for a NULL pointer or deriv_order outside the range;
 * AIM_ERR_UNSUPPORTED, with nothing written, for a state of London orbitals (a nonzero field and the London flag): its
 * basis functions are complex, with the phase factors of their centres, and the real Gaussians are not them. */
AIM_API int32_t aim_eval_ao_jet(
    const aim_wfn *wfn,
    const double *xyz,
    int32_t deriv_order,
    double *ao_out);

/* The density and its derivatives of order 0 to 2, and G and K, at many points (K - G = -lap rho / 4). It makes no
 * precision judgment and cannot see cancellation across orbital coefficients: a density from a .wfn or .wfx file can
 * lose every digit there with AIM_OK. aim_eval_density_jet judges the density's derivatives.
 * Returns AIM_OK; AIM_ERR_ARG, with nothing written, for a NULL wfn, n_pts below 0, NULL xyz_pts with points to
 * evaluate, or deriv_order outside 0 to 2; AIM_ERR_NOMEM when a worker could not allocate its scratch, or when the
 * n_pts bytes that record this could not be had: the outputs of the points of a worker that failed are then not
 * written, and the others are. */
AIM_API int32_t aim_eval_density_batch(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    int32_t compute_kinetic,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *lap_out,
    double *G_out,
    double *K_out);

/* For a state of London orbitals (CONVENTIONS.md Section 4.12) the orbitals are complex with the phased basis functions, the
 * density and its derivatives are those of the phased orbitals, and G and K are those of the mechanical momentum
 * -i grad + A, A = (1/2) B x (r - O): K - G = -lap rho / 4 still holds, and none of them depends on the gauge origin O.
 * The same holds for aim_eval_density_jet below. AIM_ERR_UNSUPPORTED, with nothing written, for such a state that cannot
 * be phased (an effective-core density, an explicit vector potential or pulse, a basis function on several centres). */

/* The density rho = sum_i n_i |psi_i|^2, with <EDF> core densities, and its derivatives at one point, to order
 * deriv_order = 0 .. AIM_AO_JET_MAX_ORDER, judged by a bound of their rounding error (CONVENTIONS.md Section 4.6):
 * rho_out[comp] for comp < AIM_AO_JET_NCOMP(deriv_order), in the order of AIM_AO_JET_INDEX. Orders 0 to 2 are the
 * bits of aim_eval_density_batch; as there, orbitals of occupation exactly 0 are left out, of rho_out and of
 * bound_out alike. The identity of bits, with the batch and between the orders asked, needs floating point evaluated
 * expression by expression (CONVENTIONS.md Section 4.6): compile the library or its hosted copy with
 * -ffp-contract=off, not as gnu17 with -march=native, which contracts across statements. Under icx the sources set
 * precise floating point themselves.
 *   bound_out (nullable, same size) bounds each |computed - exact|, to first order in DBL_EPSILON / 2, from the basis
 *     functions through the orbital contraction and the product rule. The stored weights, exponents and coefficients are
 *     taken as exact; underflow is not included. Section 4.6 gives the condition under which the underflow of one
 *     basis-function term stays below the floor; the contraction and the product rule can magnify it beyond.
 *   estimate_out (nullable, same size) is the same with less charged to each term. It is NOT a bound: errors exceed it.
 *   imprecise_out (nullable) has bit n set when order n is imprecise: some derivative of order n or its bound is not
 *     finite, or some bound is above both sqrt(DBL_EPSILON) times the size of order n and AIM_DENSITY_JET_FLOOR. The
 *     size of an order is the Frobenius norm of all its derivatives at the point. An order that vanishes as a whole, its
 *     size not above the same norm of its bounds (as at a critical point, an inversion center or a node), is judged also
 *     against T_m AIM_DENSITY_JET_LENGTH^(m - n) for the higher orders m that keep their digits, T_m their sizes.
 * Returns AIM_OK, or AIM_ERR_PRECISION with every output written when some order up to deriv_order is imprecise;
 * AIM_ERR_ARG, with nothing written, for a NULL wfn, xyz or rho_out, deriv_order outside the range or a coordinate
 * that is not finite; AIM_ERR_NOMEM. */
AIM_API int32_t aim_eval_density_jet(
    const aim_wfn *wfn,
    const double *xyz,
    int32_t deriv_order,
    double *rho_out,
    double *bound_out,
    double *estimate_out,
    int32_t *imprecise_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_JET_H */

/* include/aim/topology.h */
/*
 * aim/topology.h — Critical points, multipole approximate density, persistence & spacetime CPs
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_TOPOLOGY_H
#define AIM_TOPOLOGY_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 6. Critical Points, Bond Paths, & 4D Sylvester Inertia
 * ------------------------------------------------------------------------- */
/* Newton refinement of one critical point from seed_xyz, followed by the sampled local test (the "certify" in these
 * two names is historical). Returns AIM_OK for a Newton step below 1e-8 bohr or an exact zero gradient and Hessian
 * at positive density (rank zero, which does not pass the local test). Returns
 * AIM_ERR_CONVERGE when it did not; cp_out then holds the last iterate, with local_test_passed = 0 and
 * krawczyk_radius = -1, and its type does not describe a critical point. Other negative values leave cp_out
 * untouched. A positive krawczyk_box_halfwidth is the initial trial halfwidth; the sampled box is halved until the
 * contraction test passes or reaches the coordinate-resolution floor. A value <= 0 selects an initial 1e-4 bohr.
 * The initial halfwidth is raised to the resolution floor when necessary. No threshold is absolute in the density:
 * convergence is judged on the step, rank relative to the largest Hessian eigenvalue (1e-10). */
AIM_API int32_t aim_refine_and_certify_cp(
    const aim_wfn *wfn,
    const double *seed_xyz,
    double krawczyk_box_halfwidth,
    aim_cp *cp_out);

AIM_API int32_t aim_certify_cp_flat(
    const aim_wfn *wfn,
    const double *seed_xyz,
    double krawczyk_box_halfwidth,
    double *out_buf14);

/* -------------------------------------------------------------------------
 * Critical-point search of a molecular density
 *
 * A sampled multistart Newton search (seeds from the geometry, from the points already found, and from a
 * deterministic low-discrepancy sequence in a box about the nuclei), refined in rounds. It carries no completeness
 * guarantee: points can be missed. The Poincare-Hopf sum n - b + r - c of the points found is reported as computed.
 * When the superlevel set rho >= rho_floor is compact (the density is below rho_floor outside a box), with every
 * critical point in it listed and none degenerate, the sum is the Euler characteristic of the region rho >= rho_floor,
 * which is 1 when that region is a ball, as for most molecules. A density with zero surfaces,
 * as one orbital that a diffuse basis makes change sign far out (H2+ in aug-cc-pVQZ: two maxima of 5.5e-10 beyond a
 * closed zero surface), splits the region, and the sum is then that of its parts: AIM_CPS_SEPARATE_REGIONS says that
 * no listed bond point joins all the listed maxima (each path is followed for at most 4000 steps of at most 0.3 bohr,
 * so a maximum more than about 1200 bohr along a path is not joined, and a path from a bond point that leaves the
 * search box or reaches no listed maximum joins nothing), and aim_cp_regions numbers the regions. So a sum other
 * than 1 means points are missing (or lie outside the box or are degenerate), the superlevel set is not compact, or
 * rho >= rho_floor is not a ball; a sum of 1 does not show that none are missing. The local_test_passed member of
 * aim_cp is a contraction test sampled at 27 points of a box. Its initial halfwidth is reduced until the test passes
 * or reaches coordinate resolution; it is not an interval proof. The result is the same
 * for every backend and thread count.
 * ------------------------------------------------------------------------- */
enum aim_cp_search_flag {
    AIM_CPS_PH_MISMATCH        = 1,  /* n - b + r - c != 1 */
    AIM_CPS_TRUNCATED          = 2,  /* more points found than max_cps */
    AIM_CPS_DEGENERATE_POINTS  = 4,  /* rank < 3 zeros of grad rho were reached; not listed or counted */
    AIM_CPS_LOCAL_TEST_FAILED  = 8,  /* some listed points fail the sampled contraction test */
    AIM_CPS_STILL_FINDING      = 16, /* the last round still added points */
    AIM_CPS_BELOW_FLOOR_ZEROS  = 32, /* zeros of grad rho below rho_floor were reached and discarded */
    AIM_CPS_DENSITY_AT_BOX     = 64, /* rho >= rho_floor on a face of the box: points may lie outside it */
    AIM_CPS_SOURCE_FAILED      = 128, /* the density callback failed: nothing else in the report is a result */
    AIM_CPS_SEPARATE_REGIONS   = 256  /* no listed bond point joins all the listed maxima into one region, as far as
                                         * the paths from them reach listed maxima inside the box */
};

typedef struct aim_cp_search_options {
    double  rho_floor;    /* points of lower density are not reported; <= 0 selects 1e-10 */
    double  box_margin;   /* search box margin beyond the nuclei in bohr; <= 0 selects 12 */
    int32_t max_rounds;   /* refinement rounds after the geometric round; <= 0 selects 6 */
    int32_t reserved;     /* set to 0 */
} aim_cp_search_options;

typedef struct aim_cp_search_report {
    int32_t status_flags;       /* OR of enum aim_cp_search_flag */
    int32_t n_found;            /* non-degenerate points found */
    int32_t n_written;          /* points stored in cps_out */
    int32_t counts_nbrc[4];     /* over all n_found points */
    int32_t euler;              /* n - b + r - c of those counts */
    int32_t n_degenerate;       /* distinct degenerate zeros reached; a continuum of them gives many */
    int32_t n_local_test_failed;
    int32_t rounds;             /* refinement rounds run */
    int32_t n_new_last_round;   /* non-degenerate points first reached in the last round */
    int32_t source_status;      /* the callback's status when AIM_CPS_SOURCE_FAILED is set, else 0 */
    int64_t n_seeds;            /* Newton iterations started (seeds at or above the floor) */
    int64_t n_unconverged;
    int64_t n_left_region;      /* left the box or fell far below the floor */
    int64_t n_below_floor;      /* converged below the floor and discarded */
    double  rho_floor;
    double  box_lo[3];
    double  box_hi[3];
    double  box_face_rho_max;   /* largest density sampled on a 41 x 41 mesh of each box face */
} aim_cp_search_report;

/* A real density seen by the search. eval writes rho at xyz, and for deriv_order 2 also grad[3] and the row-major
 * hess[9] (both NULL for deriv_order 0); it returns AIM_OK or a negative status. The values must be finite wherever
 * it is called in the box: a value that is not counts as a failure with AIM_ERR_RANGE. A failure ends the search: that
 * status is returned (AIM_ERR_ARG for a positive one) and report carries AIM_CPS_SOURCE_FAILED, which tells a
 * callback's AIM_ERR_RANGE or AIM_ERR_CONVERGE apart from the search's own. It is called concurrently, each caller with its own scratch of n_scratch doubles, and must be deterministic.
 * The centres (usually the nuclei, at least one) fix the search box and the geometric seeds. */
typedef int32_t (*aim_density_jet_fn)(void *user, const double xyz[3], int32_t deriv_order, double *scratch,
                                        double *rho, double grad[3], double hess[9]);

typedef struct aim_density_source {
    aim_density_jet_fn eval;
    void           *user;
    aim_int       n_scratch;
    int32_t         n_centers;
    int32_t         n_extra_seeds;   /* optional further seeds */
    int32_t         n_mirror_planes; /* optional symmetry planes (r - mirror_point) . n = 0 of the caller, used only for
                                      * seeding; aim_search_critical_points takes none from a wavefunction in 1.7.1 */
    int32_t         reserved;        /* set to 0 */
    const double   *center_xyz;      /* [3 * n_centers] */
    const double   *extra_seed_xyz;  /* [3 * n_extra_seeds] */
    const double   *mirror_point;    /* [3] */
    const double   *mirror_normals;  /* [3 * n_mirror_planes], unit vectors */
} aim_density_source;

/* An approximate density that guides the ray integration of the basins (aim_integrate_atom_adaptive_flat and the
 * other ray entry points that take a context). The integrator finds each interatomic surface along a ray by bisection,
 * and each step is an ascent on the exact density. With a guide the bisection is first run on the guide, down to a
 * width where the guide is trusted; the exact density then checks the two ends of that interval, and the exact
 * bisection resumes inside it. A proposal that the exact density does not confirm is dropped (the call then costs two
 * ascents more than without a guide) and the bisection runs as before, so a guide changes the cost and not the
 * surface: the crossing it ends with is the crossing between the same two exactly confirmed points. A bad guide
 * therefore costs time and cannot change a result beyond the bisection width. A guide helps when the exact density is
 * expensive (a large basis, many core functions, a heavy atom) or hard to climb.
 *
 * guide->eval is called with deriv_order 0 (rho), deriv_order 1 (rho and grad[3], hess NULL), and deriv_order 2
 * (rho, grad[3], and hess[9] when BK natural-flow pre-refines angular patches and seeds critical points for
 * aim_integrate_density_basins / _flow / _flow_source), concurrently, each caller with its own scratch of
 * guide->n_scratch doubles, and must be deterministic; rho must be positive where the exact density is. On small
 * wavefunctions (below ~250 AOs) evaluating the guide can cost more than the exact basis; the guide helps when
 * the exact density is expensive (large nao, many core primitives, heavy atoms, 4c spinors) or hard to climb.
 * The multipole approximate density (aim_multipole_approx_density_as_source) is such a source. Only eval, user and n_scratch are
 * read; the attractors and centers are those of the wavefunction. The context copies the structure, not what user
 * points to: that, and the callback, must stay valid until the guide is cleared (guide NULL) or the context is
 * destroyed. The guide is optional and off by default. AIM_ERR_ARG for a NULL eval or a negative n_scratch. */
AIM_API int32_t aim_ctx_set_basin_guide(aim_ctx *ctx, const aim_density_source *guide);

/* Evaluate the selected four-component J^0 field at one Cartesian point in bohr. rho_out is required; grad_out
 * and hess_out are optional, and are written when deriv_order is at least one or two. The density is the real-space
 * contraction of the selected full-complex spinor 1-RDM with the explicit quaternion/Kramers spinor basis. */
AIM_API int32_t aim_wfx_4c_density_eval_point(
    const aim_wfx_4c_density *density,
    const double xyz_bohr[3],
    int32_t deriv_order,
    double *rho_out,
    double grad_out[3],
    double hess_out[9]);

/* The density of the small components alone, rho_S = psi_S^dagger psi_S, at one Cartesian point in bohr, with the same
 * arguments as aim_wfx_4c_density_eval_point. J^0 = rho_L + rho_S for the large-component density rho_L, so the large
 * component is the difference of the two evaluations. A density without small-component functions has rho_S = 0
 * everywhere. rho_S is the density whose boundary flux aim_mc_integrate_basins reports as small_component_boundary_flux.
 * AIM_ERR_ARG, AIM_ERR_RANGE and AIM_ERR_NOMEM as for aim_wfx_4c_density_eval_point. */
AIM_API int32_t aim_wfx_4c_density_eval_small_point(
    const aim_wfx_4c_density *density,
    const double xyz_bohr[3],
    int32_t deriv_order,
    double *rho_out,
    double grad_out[3],
    double hess_out[9]);

/* Adapt a loaded 4C J^0 handle to the general density-source interface. source_out's pointers refer into density,
 * so the handle must outlive every use of the source. Each concurrent callback requires n_scratch doubles, as set
 * by this function. This enables density-only critical-point search through aim_search_critical_points_source. */
AIM_API int32_t aim_wfx_4c_density_as_source(
    const aim_wfx_4c_density *density,
    aim_density_source *source_out);

/* As aim_search_critical_points, for any density source */
AIM_API int32_t aim_search_critical_points_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report);

/* As aim_search_critical_points_source for a source defined on a closed rectangular cell. The cell bounds are in bohr.
 * The full CP search box must lie in the cell; an insufficient cell or a named seed outside the search box returns
 * AIM_ERR_RANGE before the callback is called. Generated seeds outside the search box or cell are refused. The callback
 * is guarded against every out-of-cell query, including symmetry checks. This function does not extend or approximate
 * the source outside its declared cell. The existing unbounded source entry point and aim_density_source layout are
 * unchanged. */
AIM_API int32_t aim_search_critical_points_bounded_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const double source_lo_bohr[3],
    const double source_hi_bohr[3],
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report);

/* Metadata for a loaded native multiwavelet density snapshot. The density handle evaluates only the stored real
 * density. Native orbital arrays may be archived in the file, but this handle does not reconstruct or evaluate them.
 * Pair density, one-/two-electron integrals, and BIE operators are explicitly unavailable in this density-only v1
 * reader. cell_bohr is [xlo,xhi,ylo,yhi,zlo,zhi]; boundary_condition_codes uses the same face order and MADNESS
 * boundary enum values. The currently evaluated snapshot requires BC_FREE (2) on every face. */
typedef struct aim_native_mra_density_info {
    int64_t state_id;
    int32_t basis_order;
    int32_t n_centers;
    int64_t n_nodes;
    int64_t n_coeff_nodes;
    double mra_threshold;
    int32_t native_orbitals_in_file;
    int64_t native_orbital_count_in_file;
    int32_t pair_density_available;
    int32_t integrals_available;
    int32_t bie_available;
    double cell_bohr[6];
    int32_t boundary_condition_codes[6];
} aim_native_mra_density_info;

/* Read-only, thread-safe access to a reconstructed real MADNESS 3D density. Every coordinate and derivative uses the
 * normalized shifted-Legendre coefficients stored in the native tree; no grid projection or finite difference is
 * performed. Coordinates outside the closed native cell return AIM_ERR_RANGE. */
AIM_API void aim_native_mra_density_destroy(aim_native_mra_density *density);
AIM_API int32_t aim_native_mra_density_get_info(
    const aim_native_mra_density *density,
    aim_native_mra_density_info *info_out);
AIM_API int32_t aim_native_mra_density_eval_point(
    const aim_native_mra_density *density,
    const double xyz_bohr[3],
    int32_t deriv_order,
    double *rho_out,
    double grad_out[3],
    double hess_out[9]);
/* The handle must outlive every use of source_out. Use info.cell_bohr to bound a subsequent
 * aim_search_critical_points_bounded_source call. */
AIM_API int32_t aim_native_mra_density_as_source(
    const aim_native_mra_density *density,
    aim_density_source *source_out);

/* options may be NULL. Returns AIM_OK, AIM_ERR_RANGE if truncated, else AIM_ERR_CONVERGE if the Poincare-Hopf
 * sum is not 1; in all three cases cps_out (up to max_cps points, in order of discovery) and report are filled.
 * Past the argument checks report is always written (zeroed first); on any other failure it holds no result, and
 * cps_out is not written. */
AIM_API int32_t aim_search_critical_points(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report);

/* Flat form for foreign-function callers: cps_out14[14 * max_cps] as aim_certify_cp_flat; report_out20 =
 * {status_flags, n_found, n_written, n, b, r, c, euler, n_degenerate, n_local_test_failed, rounds, n_new_last_round,
 *  n_seeds, n_unconverged, n_left_region, n_below_floor, rho_floor, box_lo_x, box_hi_x, box_face_rho_max} */
AIM_API int32_t aim_search_critical_points_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double rho_floor,
    double box_margin,
    int32_t max_rounds,
    int32_t max_cps,
    double *cps_out14,
    double *report_out20);

/* The regions of rho >= rho_floor as the listed bond points show them: two maxima at or above the floor share a region
 * when both rising paths from a listed bond point at or above the floor end on them, directly or through other maxima,
 * without falling below rho_floor at the points where it is tested: the density is sampled at the start, the middle and
 * the end of each step, so a zero of the density that lies between two samples is not detected. A path follows steepest
 * ascent for at most 4000 steps of at most 0.3 bohr and, where
 * that stalls on a saddle (as along a symmetry axis into a ring point), goes on along an ascending eigenvector, at most
 * eight times along one path; a maximum more than about 1200 bohr along a path, or beyond a ninth saddle, is therefore
 * not joined (in the search AIM_CPS_SEPARATE_REGIONS is set, and aim_cp_regions returns AIM_ERR_CONVERGE). Each maximum's capture ball (at most 0.01 bohr) is shrunk on
 * 26 sample directions and checked at three interior points of the capture segment to stay at or above rho_floor; a
 * narrower below-floor feature missing those samples is a limit. Separate regions mean that no listed bond point joins
 * them: the density may fall below the floor between them, as across a zero surface, a bond point may be missing from
 * the list, or a path may not reach its maximum.
 *   cps[n_cps]: critical points of this density as the search lists them (xyz, rho and type are read; coordinates must
 *     be finite, within 1e6 bohr of the origin, and at least 1e-4 bohr apart, and rho must be finite);
 *   region_out[n_cps]: for a maximum at or above the floor its region, numbered from 0 in the order of the first maximum
 *     of each; for a bond point at or above the floor whose paths both end on such maxima, their region; else -1;
 *   n_regions_out: the number of regions.
 * rho_floor <= 0 selects 1e-10; give the floor of the search. Returns AIM_OK; AIM_ERR_CONVERGE, with every output
 * written, when a path from a bond point at or above the floor ends on no listed maximum, so that regions may be counted
 * apart; or, with nothing written, AIM_ERR_ARG (NULL pointers, n_cps < 0, non-finite rho_floor or cps xyz/rho, a
 * coordinate beyond 1e6 bohr, or two cps closer than 1e-4 bohr), AIM_ERR_NOMEM (allocation failure), or
 * AIM_ERR_RANGE (a density or derivative evaluation is not finite). */
AIM_API int32_t aim_cp_regions(
    const aim_wfn *wfn,
    double rho_floor,
    int32_t n_cps,
    const aim_cp *cps,
    int32_t *region_out,
    int32_t *n_regions_out);

/* The search above with default options. Returns the number of points stored (<= max_cps), or a negative status;
 * counts_nbrc_out and euler_out cover all points found. It does not signal a Poincare-Hopf mismatch or truncation
 * through its return value, and discards every other report flag (density at the box, failed local tests, degenerate
 * zeros, still finding, separate regions): check *euler_out, or call aim_search_critical_points. This search costs one to two orders of
 * magnitude more CPU time than that of libaim 1.6.0. */
AIM_API int32_t aim_find_critical_points(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t max_cps,
    aim_cp *cps_out,
    int32_t *counts_nbrc_out,
    int32_t *euler_out);

/* -------------------------------------------------------------------------
 * The multipole approximate density
 *
 * A sum over the centers of the density's atomic pieces (Becke's partition of unity), each expanded about its center
 * in real solid harmonics S_lm = r^l Y_lm up to degree lmax, with cubic-spline radial functions of t = r^2 (the log of
 * the l = 0 function and the ratios to it for l > 0). Beyond the last node the log of the l = 0 function goes on
 * linearly, with the slope that the spline has there, and the ratios stay at their last values: the multipole approximate density is
 * continuous at the join, but its gradient and Hessian are not in general. It is built from the density itself, from
 * values of order 0 on shells about each center (a Gauss-Legendre by equally spaced rule of 2 (lmax + 2)^2 points on
 * each shell, exact for polynomials of degree 2 lmax + 3, at radii r_min q^i, q the radial ratio; the last radius is
 * no farther than the nearest face of the box that margin bohr beyond the centers makes, and the shells end where the
 * density of the shell has fallen below a trillionth of the floor), and is evaluated with analytic first and second
 * derivatives. Its cost does not depend on the size of the density's own basis, so it is a small fraction of the cost of
 * the density for a wavefunction of ordinary size, and it need not be one for a density that is cheap itself. It is an
 * approximation, wrong by an amount that the search estimates by sampling and does not bound. The construction splines
 * the log of the l = 0 function and the ratios to it, so it needs the density to be positive at every center: a
 * density that is zero or not positive at a center, and a box that does not reach twice the innermost radius of a
 * center, are refused with AIM_ERR_RANGE. The partition and the radial nodes are chosen by the library: for a
 * aim_wfn the partition uses the nuclear charges (Bragg-Slater radii) and the innermost radius
 * r_min = 0.02 / sqrt(2 alpha) of the tightest primitive on each center; for a density source neither is known, the
 * centers are treated alike and r_min is 1e-3 bohr. The harmonics are real and orthonormal, without the Condon-Shortley
 * phase.
 * ------------------------------------------------------------------------- */

typedef struct aim_multipole_approx_density_options {
    int32_t lmax;          /* highest degree of the harmonics, 0..8; <= 0 selects 0 */
    int32_t reserved;      /* set to 0 */
    double  rho_floor;     /* the radial profile of a center is not followed below this density; <= 0 selects 1e-10 */
    double  box_margin;    /* the profile of a center reaches the nearest face of the box this far (bohr) beyond the centers; <= 0 selects 12 */
    double  radial_ratio;  /* ratio of consecutive radial nodes, in (1, 4]; <= 0 selects 1.46 for lmax 0, 1.33 for 1 and 2, 1.21 above */
} aim_multipole_approx_density_options;

/* Build the multipole approximate density source or of a wavefunction's density (NULL options select the defaults). Returns
 * NULL with *status_out (may be NULL) AIM_ERR_ARG (a source that the exact search would refuse, or options out of
 * range), AIM_ERR_NOMEM, AIM_ERR_RANGE (a value of the density that is not finite, a density that is not positive at
 * a center, a box too small for a shell, or more nodes than 4000), or the status of a failing density callback (a
 * positive status as AIM_ERR_ARG, as the search gives it). The callback is called with order 0 only, concurrently,
 * each caller with its own scratch of n_scratch doubles. The result is the same for every backend and thread count.
 * Release it with aim_multipole_approx_density_destroy. */
AIM_API aim_multipole_approx_density *aim_multipole_approx_density_build_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_multipole_approx_density_options *options,
    int32_t *status_out);

AIM_API aim_multipole_approx_density *aim_multipole_approx_density_build_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_multipole_approx_density_options *options,
    int32_t *status_out);

/* The multipole approximate density and its derivatives at n_pts points (deriv_order 0, 1 or 2: rho_out[n], grad_out[3 n], hess_out[9 n]
 * row-major; the arrays of the orders not asked for may be NULL). AIM_ERR_ARG for arguments out of range and for a
 * coordinate that is not finite; AIM_ERR_RANGE when a value is not finite (a point so far out that its squared
 * distance overflows), the outputs from that point on then being undefined. */
AIM_API int32_t aim_multipole_approx_density_eval(
    const aim_multipole_approx_density *approx_density,
    aim_int n_pts,
    const double *xyz,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out);

/* The multipole approximate density as a density source (for aim_search_critical_points_source or any other user of one); the multipole approximate density
 * must outlive it. */
AIM_API int32_t aim_multipole_approx_density_as_source(const aim_multipole_approx_density *approx_density, aim_density_source *source_out);

/* Adapt a Gaussian density-fit handle to aim_density_source; gdf must outlive source_out. */
AIM_API int32_t aim_gaussian_df_as_source(
    const aim_gaussian_df *gdf,
    aim_density_source *source_out);

AIM_API void aim_multipole_approx_density_destroy(aim_multipole_approx_density *approx_density);

/* -------------------------------------------------------------------------
 * Multipole-approximate-density-seeded critical-point search (opt-in)
 *
 * The search builds the multipole approximate density (density values of order 0 on atom-centered shells), estimates its error from the
 * density and its gradient at points that the build did not use, searches the multipole approximate density for critical points with the
 * exact search's own multistart Newton (cheap: no density call), and refines each point it finds by Newton's method on
 * the density itself. It then runs the search of aim_search_critical_points_source on the density over the danger
 * zone alone, with the refined points as seeds. Every point it returns was reached by Newton's method on the density
 * and went through the sampled local test of the exact search, whose result it carries in local_test_passed: a point
 * that fails the test is listed and flagged, as in the exact search. No point comes from the multipole approximate density.
 *
 * The danger zone is the set of points where the multipole approximate density cannot rule out a zero of grad rho: |grad rho~| <= L ||hess
 * rho~||_F (Frobenius norm), and the larger of rho~ and its spherical part (the terms of degree 0) is at least
 * 1e-4 rho_floor. Where rho~ itself is not positive (the harmonics of degree 1 and up can take it through zero where
 * the density is small) the gradient test is not applied. L is a length, set for each decade of rho~ at 1.5 times the
 * largest value of |grad rho - grad rho~| / ||hess rho~||_F on the validation sample and at the refined points in that
 * decade and the decades beside it (a decade without a sample takes the nearest one that has). The validation sample is
 * the density and its gradient at the geometric means of neighboring radial nodes, in the directions of the angular
 * rule shifted by half a step, along the six coordinate half-axes and towards and away from each of the six nearest
 * other centers. A seed outside the zone does not start; the nuclei and the caller's extra seeds (and with them the
 * refined points) always do. The 41 x 41 mesh of each box face is evaluated only where the same screen is passed, so
 * box_face_rho_max and AIM_CPS_DENSITY_AT_BOX rest on those points. Where the sample shows the multipole approximate density to be poor,
 * the zone grows, and the saving is then only that of the screens. Where the sample does not reach, the zone cannot
 * grow: a feature of the density that no center expands (a narrow bump away from every center) is carried only by
 * the harmonics of the centers, and the sample may not see it. List every center of the density (for a wavefunction
 * the nuclei are the centers). tests/test_multipole_approx_density.c has a density with such a bump: the seeded search finds it only
 * when the center of the bump is listed.
 *
 * Checks. If the Poincare-Hopf sum of the points found is not 1 (AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_SUM), or a guaranteed pair
 * of the multipole approximate density has no counterpart among them (_PAIR), the full exact search runs and its result is returned, bit
 * for bit that of aim_search_critical_points_source (both checks look at every point found, whether or not max_cps
 * cuts the list that is returned). The calls of the failed attempt stay in the count. The attempt stops at the end of
 * its third round when its sum is not 1, where the exact search would go on to its last; when the pair check fails
 * the attempt has run to its end, and the fallback costs the exact search plus the whole attempt, which has come to
 * as many calls as the exact search itself (in the sweep of random models, case random of tests/test_multipole_approx_density.c, the
 * worst seeded search took about twice the calls of the exact one), and has no bound. So the cost of a seeded search
 * is not at most that of the exact one; the report gives the calls of each phase.
 *
 * What the multipole approximate density guarantees, and what it does not. If |rho - rho~| <= eps over the box, the stability theorem of
 * persistence diagrams (Cohen-Steiner, Edelsbrunner and Harer, 2007) gives every persistence pair of rho~ whose
 * persistence exceeds 2 eps a pair of rho whose critical values are within eps of its own. The persistence pairs of the
 * multipole approximate density are those of dimension 0 (a maximum, the bond point at which it joins a higher one) and dimension 2 (a ring
 * point, the cage or the outside it joins), found by following gradient paths from each bond and ring point; bond points
 * and ring points that only close and fill cycles (dimension 1) are counted in n_loops and not paired. eps is taken
 * for each pair in its own window, from the lowest density up to its higher critical value plus its persistence: where
 * the density and the multipole approximate density are both above the window they are not compared, so the cores do not enter. A guaranteed
 * pair is matched when both its points have a counterpart among the points found: the same type, a density within
 * 2 eps of the multipole approximate density's value there, and a position within 0.5 bohr of the point or of the point its refinement
 * reached. The theorem controls critical values and not positions; the position is a further condition of this
 * library, which a pair whose points the refinement carried farther away fails, and the search then falls back (safe,
 * and costly). eps and L are estimates from a sample, not bounds: the stability theorem and the zone argument give a
 * guarantee only to the extent that the sample shows the true errors, and the search of the zone is a sampled
 * multistart like every other. The pairs are those of the critical points that the multipole approximate density's own sampled search
 * listed; the theorem presumes that list complete, and multipole_approx_consistent only says that it is not obviously
 * incomplete. A pair of the density below 2 eps need not be in the multipole approximate density: the zone search is what looks for it.
 * Nothing here proves completeness. The result is the same for every backend and thread count.
 * ------------------------------------------------------------------------- */
enum aim_multipole_approx_density_fallback {
    AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_NONE  = 0,
    AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_BUILD = 1, /* the multipole approximate density could not be built (centers closer than 1e-8 bohr, a density that is not positive at a center, a box too small) or its own search failed */
    AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_SUM   = 2, /* the Poincare-Hopf sum of the points found was not 1 */
    AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_PAIR  = 3  /* a guaranteed pair of the multipole approximate density had no counterpart among the points found */
};

typedef struct aim_multipole_approx_density_report {
    int32_t used;                 /* 1: the points returned come from the seeded search; 0: from the exact search alone (no
                                   * multipole approximate density asked for, the multipole approximate density could not be built, or the fallback ran, in which case
                                   * the points of the failed attempt are discarded, whether or not they equal the exact
                                   * search's: fallback_reason says which check failed) */
    int32_t lmax;                 /* degree of the multipole approximate density (0 when none was built) */
    int32_t fallback;             /* 1: the full exact search ran as the fallback, for the reason in fallback_reason */
    int32_t fallback_reason;      /* enum aim_multipole_approx_density_fallback */
    int32_t n_candidates;         /* critical points of the multipole approximate density, at or above the floor, in the box */
    int32_t n_candidates_refined; /* of them, those that Newton's method on the density took to a critical point */
    int32_t n_pairs;              /* persistence pairs of the multipole approximate density, dimensions 0 and 2 */
    int32_t n_pairs_guaranteed;   /* of them, those of persistence above twice their window error: 0 unless multipole_approx_consistent */
    int32_t n_pairs_matched;      /* of those, the pairs of which both points have a counterpart among the points found */
    int32_t n_loops;              /* bond points of the multipole approximate density that join no two components, so close a cycle (dimension 1) */
    int32_t n_zone_found;         /* points found that are not a refined candidate: the search of the zone found them */
    int32_t multipole_approx_consistent;   /* 1: the multipole approximate density's own sum n - b + r - c is 1, nothing degenerate, every path ended on a
                                   * point of its list, and as many bond points as ring points close cycles */
    int64_t n_eval_build;         /* values of the density (order 0) used to build the multipole approximate density */
    int64_t n_eval_validation;    /* values, gradients and Hessians (order 2) used to estimate its error */
    int64_t n_eval_refine;        /* density calls of the Newton refinement of the candidates */
    int64_t n_eval_zone;          /* density calls of the search of the danger zone, with the local tests */
    int64_t n_eval_fallback;      /* density calls of the full exact search, when it ran (alone or as the fallback) */
    int64_t n_eval_total;         /* the sum of the five: every call of the density callback that was made, one that failed
                                   * included (the near-nuclear seeds of a wavefunction's exact search, at most 121 calls
                                   * per atom, are not in it) */
    int64_t n_seeds_refused;      /* seeds that the zone kept from starting */
    int64_t n_face_points_refused;/* box-face mesh points at which the density was not evaluated */
    double  error_rho;            /* sampled sup |rho - rho~| where either is >= 1e-4 rho_floor */
    double  error_grad;           /* sampled sup |grad rho - grad rho~| in the same region */
    double  error_length;         /* sampled sup |grad rho - grad rho~| / ||hess rho~||_F there, in bohr */
    double  zone_length;          /* 1.5 times the larger of error_length and the same at the refined points: the largest
                                   * L of the zone */
    double  max_point_gradient;   /* the largest |grad rho~| at a refined point (the multipole approximate density's own gradient error there) */
    double  min_pair_persistence; /* the least persistence among the guaranteed pairs (0 if none) */
} aim_multipole_approx_density_report;

/* As aim_search_critical_points_source and aim_search_critical_points, with the multipole approximate density of approx_options (NULL:
 * no multipole approximate density, the exact search alone, and approx_report, if given, says so and counts its density calls). The
 * floor and the box margin of options are those of the multipole approximate density too (those of approx_options are for
 * aim_multipole_approx_density_build_source and _wfn alone). report and the return value are those of the search that produced the
 * points: AIM_OK, AIM_ERR_RANGE for a list cut off at max_cps, AIM_ERR_CONVERGE for a Poincare-Hopf sum other
 * than 1 (which first sends the search to the fallback), or the status of a failing callback with the report of a
 * failed source. The points are in the order that search found them, which is not the order of the exact search. The
 * density callback is called with order 0 (the build) and 2, concurrently, each caller with its own scratch. */
AIM_API int32_t aim_search_critical_points_multipole_approx_density_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *options,
    const aim_multipole_approx_density_options *approx_options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report,
    aim_multipole_approx_density_report *approx_report);

AIM_API int32_t aim_search_critical_points_multipole_approx_density(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    const aim_multipole_approx_density_options *approx_options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report,
    aim_multipole_approx_density_report *approx_report);

/* Evaluate one center's Becke-partitioned solid-harmonic piece of a multipole approximate density. */
AIM_API int32_t aim_multipole_approx_density_eval_center(
    const aim_multipole_approx_density *approx_density,
    int32_t center_idx,
    aim_int n_pts,
    const double *xyz,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out);

/* Superlevel persistence merge tree mapping shallow field-induced ripples back to surviving
 * superbasin maximum attractors along bond paths (and recording loop bond/ring cycles). */
typedef struct aim_persistence_peak {
    int32_t cp_index;
    int32_t parent_peak;
    int32_t saddle_cp_index;
    int32_t superbasin_maximum_peak;
    int32_t nearest_atom;
    int32_t is_superbasin_maximum;
    double  xyz[3];
    double  rho;
    double  persistence;
} aim_persistence_peak;

typedef struct aim_persistence_report {
    int32_t n_peaks;
    int32_t n_superbasin_maxima;
    int32_t n_folded_ripples;
    int32_t n_loop_bonds;
    int32_t n_loop_rings;
    int32_t graph_consistent;
    double  persistence_tol;
    double  atom_capture_bohr;
} aim_persistence_report;

AIM_API int32_t aim_persistence_superbasins(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_multipole_approx_density *approx_density,
    const aim_multipole_approx_density_options *approx_options,
    const aim_cp_search_options *cp_options,
    int32_t n_cps,
    const aim_cp *cps,
    double persistence_tol,
    double atom_capture_bohr,
    int32_t max_peaks,
    aim_persistence_peak *peaks_out,
    aim_persistence_report *report_out);

AIM_API int32_t aim_persistence_superbasins_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_multipole_approx_density_options *approx_options,
    const aim_cp_search_options *cp_options,
    double persistence_tol,
    double atom_capture_bohr,
    int32_t max_peaks,
    aim_persistence_peak *peaks_out,
    aim_persistence_report *report_out);

AIM_API int32_t aim_trace_bond_path(
    const aim_wfn *wfn,
    const double *bcp_xyz,
    int32_t direction_sign,
    double max_step_bohr,
    int32_t max_steps,
    double *path_xyz_out,
    int32_t *termi_atom_out);

/* Inertia of a symmetric n x n matrix (n <= 4) after a diagonal congruence that equilibrates it, which preserves
 * the inertia; with error bounds the decision follows a change of the units of any coordinate, without them it can
 * still depend on those units. inertia_out4 = {n_pos, n_neg, n_zero, n_undetermined}; n_zero counts rows that are exactly zero. Returns AIM_OK when n_undetermined is 0, else
 * AIM_ERR_CONVERGE with the output filled.
 * err_rowmajor (n x n, >= 0) bounds the error of each entry: a sign is decided only where the equilibrated
 * eigenvalue exceeds the norm of the equilibrated error (tol is not used). With err_rowmajor NULL there is no such
 * bound: eigenvalues within tol (<= 0 selects 1e-10) of zero, relative to the largest equilibrated one, are
 * undetermined, as are rows no larger than 64 machine epsilons of the largest entry. That is a heuristic: noise above
 * that level in an otherwise null direction is taken for curvature. */
AIM_API int32_t aim_symmetric_inertia(
    int32_t n,
    const double *a_rowmajor,
    const double *err_rowmajor,
    double tol,
    int32_t *inertia_out4);

/* aim_symmetric_inertia of a 4 x 4 matrix without error bounds: rank_sig_out = {n_pos + n_neg, n_pos - n_neg}.
 * Returns AIM_ERR_CONVERGE, with rank_sig_out filled from the decided eigenvalues, when any is undetermined. */
AIM_API int32_t aim_spacetime_sylvester_4d(
    const double *hess4x4_rowmajor,
    double eig_tol,
    int32_t *rank_sig_out);

/* 4D Spacetime Critical Points (grad4 rho = (d_t rho, grad rho) = 0, 4x4 Hessian H_(4),
 * and continuity residual d_t rho + div j = 0) over a multi-frame trajectory. */
enum aim_spacetime_cp_type {
    AIM_STCP_DEGENERATE = 0,
    AIM_STCP_MAXIMUM    = 1, /* spacetime event: rank=4, sig=-4 (4 negative eigenvalues) */
    AIM_STCP_SADDLE_1   = 2, /* spacetime event: rank=4, sig=-2 (3 neg, 1 pos) */
    AIM_STCP_SADDLE_2   = 3, /* spacetime event: rank=4, sig= 0 (2 neg, 2 pos) */
    AIM_STCP_SADDLE_3   = 4, /* spacetime event: rank=4, sig=+2 (1 neg, 3 pos) */
    AIM_STCP_MINIMUM    = 5, /* spacetime event: rank=4, sig=+4 (4 positive eigenvalues) */
    AIM_STCP_STATIONARY_RIDGE = 6 /* rank=3: exact time tangent with a nondegenerate spatial jet */
};

typedef struct aim_spacetime_cp {
    double  tx[4];               /* {t_au, x_bohr, y_bohr, z_bohr} */
    double  rho;
    double  grad4[4];            /* {d_rho_dt, gx, gy, gz} */
    double  hess4[16];           /* row-major 4x4 Hessian H_(4) */
    double  eig4[4];             /* ascending eigenvalues of H_(4) */
    double  current3[3];         /* probability current j at (t, x) */
    double  div_current;         /* nabla . j at (t, x) */
    double  continuity_residual; /* d_t rho + div j; stationary API sets d_t rho exactly to zero */
    int32_t rank;
    int32_t signature;
    int32_t type;                /* enum aim_spacetime_cp_type */
} aim_spacetime_cp;

typedef struct aim_spacetime_options {
    double  rho_floor;
    double  grad4_tol;
    double  step_tol;
    double  eig_tol;
    double  dup_tol;
    double  box_margin;
    int32_t max_newton;
    int32_t n_time_substeps;
} aim_spacetime_options;

AIM_API int32_t aim_spacetime_eval_frames(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfn * const *frames,
    const double *times_au,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out);

AIM_API int32_t aim_search_spacetime_critical_points(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfn * const *frames,
    const double *times_au,
    const aim_spacetime_options *options,
    int32_t max_cps,
    aim_spacetime_cp *cps_out,
    int32_t *n_found_out);

AIM_API int32_t aim_spacetime_eval_4c_frames(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfx_4c_density * const *frames,
    const double *times_au,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out);

AIM_API int32_t aim_search_spacetime_4c_critical_points(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfx_4c_density * const *frames,
    const double *times_au,
    const aim_spacetime_options *options,
    int32_t max_cps,
    aim_spacetime_cp *cps_out,
    int32_t *n_found_out);

/* Explicit stationary-model evaluations of one scalar density or 4c J^0 field. The caller asserts that the supplied
 * state/density is stationary; these routines do not infer stationarity from a single WFX or validate that it is an
 * eigenstate. They set d_t rho and the time/mixed Hessian block exactly to zero, then embed the analytic spatial jet in
 * coordinates (t,x,y,z). Rank and signature are taken from the spatial Hessian. For a nondegenerate spatial critical
 * point, output has rank=3 and type=AIM_STCP_STATIONARY_RIDGE (one exact time tangent), not a rank-4 spacetime event.
 * The returned grad4 lets the caller check that the supplied location is in fact spatially critical.
 *
 * current3 uses the probability-current convention of the selected field. For a scalar electron density it is
 * j = Im sum_i n_i psi_i^* grad(psi_i) + rho A/c, with the Gaussian vector potential A and electron charge -1; for
 * 4c J^0 it is the Dirac current c psi^dagger alpha psi. In the scalar call tx[0] samples any external field used by
 * the current; it does not estimate d_t rho. continuity_residual is d_t rho + div j, with d_t rho set to zero by the
 * explicit stationary model. It is a control value, not proof of stationarity or a worldtube balance.
 * The 4c call returns AIM_ERR_UNSUPPORTED when the stored components do not determine the spatial current. Both calls
 * return AIM_ERR_CONVERGE with output written when the Hessian inertia is undetermined at eig_tol. */
AIM_API int32_t aim_spacetime_eval_stationary(
    const aim_wfn *wfn,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out);

AIM_API int32_t aim_spacetime_eval_4c_stationary(
    const aim_wfx_4c_density *density,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out);

/* -------------------------------------------------------------------------
 * 7c. Live Candidate Selector Evaluators (All Green & Best-Case-Green Fields)
 * ------------------------------------------------------------------------- */
typedef struct aim_selector_eval_options {
    const char *selector_id;            /* "rho", "f_of_rho", "J0_space", "J0_spacetime", "rho_prop", "gamma_MC", "rho_S", "rho_L" */
    double      frame_velocity_au[3];   /* Boost velocity v (|v| < c) defining slice 4-velocity u^mu = Lambda(c, v) */
    int32_t     f_transform_kind;       /* 0: rho^gamma, 1: ln(rho + eps), 2: rho / (1 + alpha * rho) */
    double      f_param;                /* Parameter gamma / eps / alpha (default 1.0 or 1e-14 if <= 0) */
    int32_t     n_species;              /* Multicomponent species count for gamma_MC (default 1) */
    const double *species_masses_au;    /* Nullable [n_species] masses in m_e = 1 a.u. (electron = 1.0) */
    const aim_wfn *const *species_wfns; /* Nullable [n_species] species wavefunctions */
    const aim_wfn *small_wfn;           /* Nullable 4c small-component companion wavefunction */
    double      current_velocity_au[3]; /* Spinor/flow drift velocity v_j for synthetic/model 4c checks */
    double      time_au;                /* Coordinate time t for J0_spacetime slice */
    double      omega_drive_au;         /* Drive frequency omega for time-modulated density */
    double      drive_amp_au;           /* Relative modulation amplitude A for J0_spacetime */
} aim_selector_eval_options;

typedef struct aim_selector_eval_handle aim_selector_eval_handle;

AIM_API int32_t aim_selector_source_create(
    const aim_wfn *primary_wfn,
    const aim_selector_eval_options *opt,
    aim_selector_eval_handle **handle_out,
    aim_density_source *src_out,
    aim_selector_info *meta_out);

AIM_API void aim_selector_source_destroy(aim_selector_eval_handle *h);

AIM_API int32_t aim_selector_eval_spacetime_hessian4(
    const aim_selector_eval_handle *h,
    double t_au,
    const double xyz[3],
    double *val_out,
    double grad4_out[4],
    double hess16_out[16],
    int32_t *rank4_out,
    int32_t *sig4_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_TOPOLOGY_H */

/* include/aim/basin.h */
/*
 * aim/basin.h — Adaptive ray/BK-flow basin integrators, Zero-ODE IAS & 3D/4c BIE
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_BASIN_H
#define AIM_BASIN_H


#ifdef __cplusplus
extern "C" {
#endif

/* One ray of the basin of a listed attractor of a density source (for the four-component J^0 field, the source of
 * aim_wfx_4c_density_as_source), integrated per steradian from the attractor target: out11 = {N, dx, dy, dz, volume,
 * NaN, NaN, NaN, radial error of N, NaN, NaN}. The source gives the density only, so G, K and V_BIE, which need a
 * wavefunction, are NaN. The attractors are the points that the caller lists (usually the nuclei or the maxima of
 * aim_search_critical_points_source), n_attractors of them, xyz in bohr; each is given a capture radius of 0.12 of the
 * distance to the nearest other one, between 0.008 and 0.04 bohr. A context with a guide
 * (aim_ctx_set_basin_guide) uses it for this call; ctx may be NULL. AIM_ERR_ARG for invalid arguments and a source
 * that fails. The ray is one of the rays of aim_integrate_atom_adaptive_flat's cubature, with the same ascents and
 * tolerances. */
AIM_API int32_t aim_ray_basin_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    const double *dir3,
    double tol_N,
    double *out11);

/* -------------------------------------------------------------------------
 * 7. Analytical Boys-Hermite / McMurchie-Davidson 3D Punctured-Maxwell Fields
 * ------------------------------------------------------------------------- */
/* Returns AIM_OK; AIM_ERR_ARG, with nothing written, for a NULL wfn, n_pts below 0 or NULL xyz_pts with points to
 * evaluate; AIM_ERR_UNSUPPORTED when u_bie_A_out is asked of a handle whose pair density is unavailable;
 * AIM_ERR_NOMEM when a worker could not allocate its scratch, or when the n_pts bytes that record this could not be
 * had: the outputs of the points of a worker that failed are then not written, and the others are. */
AIM_API int32_t aim_eval_maxwell_fields_batch(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t punctured_atom_A,
    double *phi_tot_out,
    double *E_tot_out,
    double *phi_e_out,
    double *E_e_out,
    double *u_bie_A_out);

/* -------------------------------------------------------------------------
 * 8. Symmetry-Projected & C1 Zero-Flux Basin + 3D Punctured-Maxwell BIE
 * ------------------------------------------------------------------------- */
/* The whole-molecule entry points of this section (aim_integrate_basins, _sym, _flat, _tol, _zero_ode and
 * _zero_ode_flat) partition space among one attractor per nucleus. They return AIM_ERR_CONVERGE, with every output
 * written as for AIM_OK, when some basin is not converged (aim_basin_report.converged = 0): its angular tolerance
 * was not met, or some ascent ended on a density maximum of 1e-8 or more that belongs to no nucleus (a non-nuclear
 * attractor, or a maximum in the tail of a Gaussian basis; the electrons of its basin are then shared among the nuclei
 * on no topological ground: a point whose ascent ends there goes to the atom whose attractor (its density
 * maximum, which for hydrogen lies off the nucleus) is nearest to that point, on every call path), or the capture
 * ball of some nucleus or ghost centre cannot be verified (as at a
 * counterpoise ghost atom without a density maximum; aim_integrate_atom_adaptive then reports converged = 0 on every
 * atom, also where its population is not affected). aim_integrate_density_basins gives each such non-nuclear maximum that the critical-point search lists
 * its own basin.
 *
 * `aim_integrate_basins_sym` and `aim_integrate_basins_sym_tol` detect exact point-group symmetry on the
 * geometry and wavefunction: under `AIM_SYM_MAXIMAL`, only certified symmetry-unique orbit representatives
 * are integrated, and when `unfold_full_orbit != 0` partner rows are unfolded via exact orthogonal site
 * rotations; under `AIM_SYM_C1`, every atom is integrated independently (`n_unique_computed_out == natoms`).
 * The BK `_flow_sym` entry point takes the group of the run's symmetry state (the orbital proof where the state has
 * orbitals, a sampling certificate with a site sentinel otherwise; the tolerance follows the convergence the state
 * declares) and projects from the subgroup under which its attractors close. */
AIM_API int32_t aim_integrate_basins_sym(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    int32_t sym_mode,          /* AIM_SYM_MAXIMAL or AIM_SYM_C1 */
    int32_t unfold_full_orbit,
    aim_atom_result *atoms_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out);

AIM_API int32_t aim_integrate_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    aim_atom_result *atoms_out,
    double *delta_pair_out,
    double *summary_out);

AIM_API int32_t aim_integrate_basins_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    double *atoms_flat_out,
    double *summary_out4);

/* Radial quadrature report of one basin. The estimates cover the radial rule only; the angular estimate is in
 * aim_basin_report. There is no converged member: aim_integrate_basins_tol says it by AIM_ERR_CONVERGE. */
typedef struct aim_basin_error {
    double  radial_error_N;       /* electrons: sum of |Kronrod - Gauss| over accepted panels */
    double  radial_error_L;       /* hartree, for int (K - G) */
    int64_t n_points;             /* integration samples or flow seeds used for this basin */
    int32_t n_unconverged_panels; /* panels accepted at the bisection limit */
} aim_basin_error;

/* Achieved errors of one basin integrated adaptively in angle and radius. The estimates are differences between
 * successive rules and exclude surface-position uncertainty. The ray is sampled every 0.3 bohr to 8 bohr, then
 * every 30 percent of r (finer near atoms more than 6 bohr from the origin). Additional ascents probe changes
 * between foreign owners, dips in the smallest |grad ln rho| on an ascent, and transverse gradient reversals.
 * The reversal test also uses the projection toward the nearest competing attractor off the ray. Points on either
 * side of every change of owner are confirmed by ascent with a lateral tolerance of 3e-9 bohr per step. If the
 * list of 2048 probes fills, some crossings can retain coarser owners and the ray is counted in
 * n_unconverged_panels with converged 0. A segment or gap between probes can still be missed, and so can a
 * change of surfaces narrower than the meridian scan and the quadrature nodes. Further limits:
 *  - Radial panels accepted at the bisection limit are counted in n_unconverged_panels; converged = 1 then still says
 *    that the summed radial estimates meet tol_N (with compute_bie tol_E) and, for int (K - G), 20 times
 *    min(tol_N, 1e-5) hartree (20 tol_L in aim_integrate_basins_tol). The angular rule holds its own estimate for
 *    L = K - G to the same bound. The volume has no error control and converges more slowly than the population.
 *  - A single ray near tangency to an interatomic surface has been seen wrong by up to 4e-4 electron per steradian.
 *  - A missing attractor is detected only where a sampled ascent ends on it, on a maximum of density 1e-8 or more
 *    that is no listed attractor. A listed point is checked to be a maximum (below).
 *  - An incomplete attractor list can cost about ten times the complete one before it reports converged = 0, and a
 *    very extended system (a chain of 290 bohr) can run out of ray probes and report converged = 0. */
typedef struct aim_basin_report {
    double  radial_error_N;
    double  radial_error_L;
    double  radial_error_E;       /* hartree, for G + V_BIE; 0 without compute_bie */
    double  angular_error_N;      /* electrons */
    double  angular_error_E;      /* hartree */
    int64_t n_rays;                    /* ray work; a shared-owner row carries the common batch count, not an apportioned count; 0 for a
                                        * basin that is the image of another under an operation of the group that the state certifies
                                        * (aim_integrate_density_basins_bie and _ray, and the ray fallback of aim_integrate_density_basins,
                                        * as in the regional route): its row has the representative's values, its own centre and its
                                        * dipole turned by the operation, and nothing was integrated for it */
    int64_t n_points;                  /* point work; a shared-owner row carries the common batch count, not an apportioned count; 0 for an image */
    int32_t n_unconverged_panels; /* includes rays with more than 16 segments and rays left unresolved */
    int32_t converged;            /* 1: the angular and radial estimates met tol_N, the bound on int (K - G) above (and
                                   * tol_E) within max_rays, no ray was left unresolved (an ascent that could not be
                                   * followed to a listed attractor or that ended on a maximum of density 1e-8 or more
                                   * that is not listed, more than 16 segments, more than 24 changes of surfaces on a
                                   * meridian, or probes exhausted), and every listed attractor and capture ball was
                                   * verified (below) */
} aim_basin_report;

/* An ascent that comes within a capture radius of a maximum, 0.12 of the distance to the nearest other one within
 * 0.008 to 0.04 bohr, is taken to be in its basin. Each listed attractor must be a maximum: Newton iteration from it
 * has to reach a point of negative definite Hessian of ln rho within half the radius, and two entries must not reach
 * the same one. Each ball is checked by ascents from sample points on its sphere (among them along the principal axes
 * of the maximum, where critical points born from it lie) and reduced where one of them belongs elsewhere (a saddle
 * inside the ball, as just after a pitchfork). report.converged is 0 for every basin of the call when any entry or
 * ball cannot be verified, as happens at a counterpoise ghost atom or a proton inside the density of a heavy
 * neighbor. aim_integrate_density_basins_ray also keeps each radius below a tenth of the distance to the nearest
 * listed saddle or minimum. The checks are sampled, not a proof.
 *
 * An ascent that the unit-speed rule cannot finish (beside a nearly degenerate pair of critical points, where the
 * density is almost flat along one axis) is carried on by exponential steps of the linearized gradient field, whose
 * lateral tolerance is 3e-7 bohr at the finest.
 *
 * Where two nuclei of positive charge, or two listed attractors, are closer than 1 bohr, the lengths built into the
 * integrator (capture radii, probe steps, ascent steps) are taken in units of that distance.
 *
 * Legacy ray cubature: every segment of every ray from the nucleus that ascends to it. With compute_bie ownership is followed
 * to 1e4 bohr and a ray still inside there runs to infinity; without it a ray still inside ends once it has left
 * every nucleus by 4 bohr and the density is negligible. The directions are
 * (theta, phi) about a pole towards a neighbouring atom. Each meridian is split at the polar angles where the set of
 * interatomic surfaces met by the ray changes (the ray integral has a square-root onset there) and integrated with
 * adaptive Gauss-Kronrod 7/15 panels; the meridians are integrated over phi with the same rule, adaptively, until
 * the angular estimates meet tol_N electrons and, with compute_bie, tol_E hartree, or max_rays is reached (0: first
 * mesh only). The angular estimate is the difference |Kronrod - Gauss| in phi plus that of the meridians.
 * Atomic BIE energies cover all of space exactly once: the ascent follows grad ln(rho), which remains defined
 * where rho underflows. aim_integrate_basins and the explicit *_ray entries use adaptive cubature with
 * tol_N = 5e-5, tol_E = 3e-3 and max_rays = 400000 per atom (overridable via ctx/tol parameters).
 *
 * max_rays limits refinement only: the initial adaptive mesh is always evaluated in full, and it grows as tol_N
 * falls (a call with max_rays = 1 can take thousands of rays).
 * AIM_OK does not mean converged: this call and aim_integrate_attractor_basin_ray return AIM_OK with
 * report_out->converged = 0, and say nothing when report_out is NULL. */
AIM_API int32_t aim_integrate_atom_adaptive(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    aim_atom_result *atom_out,
    aim_basin_report *report_out /* may be NULL */);

/* Whole-molecule symmetry-aware adaptive basin integration with explicit
 * tolerances, optional per-basin quadrature reports, and orbit unfolding.
 * Under AIM_SYM_MAXIMAL, integrates each certified unique orbit representative
 * once via aim_integrate_atom_adaptive and unfolds symmetry-equivalent atoms
 * when unfold_full_orbit != 0. */
AIM_API int32_t aim_integrate_basins_sym_tol(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    int32_t sym_mode,
    int32_t unfold_full_orbit,
    aim_atom_result *atoms_out,
    aim_basin_report *reports_out, /* may be NULL */
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out);

/* BK single-basin convenience call. attractor_xyz must list every density maximum and target selects one by its
 * coordinate, including non-nuclear maxima. The implementation searches the complete critical-point list and
 * integrates all listed basins before returning the requested result via adaptive cubature.
 * Unavailable fields in atom_out and report_out are NaN. */
AIM_API int32_t aim_integrate_attractor_basin(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    int64_t max_rays,
    aim_atom_result *atom_out,
    aim_basin_report *report_out /* may be NULL */);

/* The previous steepest-ascent ray cubature on one listed maximum, as aim_integrate_atom_adaptive without BIE, for
 * the basin of attractor target in a list of the maxima of the density given by the caller (from a critical-point
 * search): attractor_xyz[3 n_attractors]. The maxima need not belong to nuclei. The list must hold them all: an
 * ascent that reaches none is assigned to the nearest one; when it ends on a maximum of density 1e-8 or more that is
 * not listed, the report has converged = 0. This includes maxima in the tail of a Gaussian basis, which the
 * one-attractor-per-nucleus entry points give to the nearest atom. Maxima of lower density are not reported. A listed
 * point that is no maximum gives converged = 0 for every basin. The attractors must be finite, within 1e6 bohr of the
 * origin and 1e-4 bohr apart. An attractor within 0.3 bohr of a nucleus whose basin holds that nucleus counts as that
 * atom's (its rays start on the nucleus and atom_out carries its charge); otherwise atom_out->nuclear_charge is 0 and
 * the rays start on the attractor. atom_out->atom_index is target. */
AIM_API int32_t aim_integrate_attractor_basin_ray(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    int64_t max_rays,
    aim_atom_result *atom_out,
    aim_basin_report *report_out /* may be NULL */);

/* As aim_integrate_attractor_basin_ray with optional unforced Punctured-Maxwell BIE
 * for both nuclear attractors and non-nuclear attractors (using punctured_atom_A = -1
 * on NNA basins whose nucleus index is absent). */
AIM_API int32_t aim_integrate_attractor_basin_bie(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    aim_atom_result *atom_out,
    aim_basin_report *report_out /* may be NULL */);

/* Flat form of aim_integrate_attractor_basin; atom_out14 and report_out9 as aim_integrate_atom_adaptive_flat */
AIM_API int32_t aim_integrate_attractor_basin_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    int64_t max_rays,
    double *atom_out14,
    double *report_out9);

/* Flat form of the explicit legacy ray entry point. The default
 * aim_integrate_attractor_basin_flat uses Biegler–König natural flow. */
AIM_API int32_t aim_integrate_attractor_basin_ray_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    double tol_N,
    int64_t max_rays,
    double *atom_out14,
    double *report_out9);

/* -------------------------------------------------------------------------
 * Default whole-molecule integration of all listed density basins
 *
 * aim_integrate_density_basins now uses the Biegler–König natural-flow
 * coordinates: each listed (3,-3) maximum has an inner beta sphere, a radial
 * core integral, and outward reverse-gradient trajectories with an evolved
 * flow Jacobian. It returns one result per listed maximum, including
 * non-nuclear attractors. The critical-point search and launch-sphere checks
 * remain sampled diagnostics, and the embedded angular errors are estimates,
 * not certificates of coverage or basin ownership. No closure correction is
 * applied. If a basin flow fails while the critical-point search has a valid
 * Euler count, the default wrapper retries the molecule with the compatibility
 * ray cubature and sets AIM_DBAS_FLOW_FALLBACK; the explicit _flow API never
 * falls back. After a fallback, each basin the flow integrated to convergence is compared with
 * its ray result: populations more than 2 tol_N apart cannot both be right, so that basin is reported unconverged and
 * the call returns AIM_ERR_CONVERGE, with the results written. Near saddles very close to a maximum, as just after
 * a bifurcation, both methods have been seen to report converged populations wrong by more than 10%; the explicit
 * _ray and _flow entry points and aim_integrate_atom_adaptive have no such cross-check. Fields not computed by the selected path in aim_atom_result
 * and aim_basin_report are NaN.
 *
 * The previous steepest-ascent ray cubature remains available explicitly as
 * aim_integrate_density_basins_ray. tol_N is the absolute population tolerance
 * and also controls the scaled errors of the other five integrals. max_rays sets
 * an approximate flow-ray refinement budget; zero selects the initial adaptive
 * angular mesh only. Use the _flow entry point below for direct control of the
 * cutoff, trajectory tolerance, radial/angular error budget, and patch count.
 * ------------------------------------------------------------------------- */
enum aim_density_basins_flag {
    AIM_DBAS_PH_MISMATCH               = 1,  /* the search's n - b + r - c != 1: points are missing */
    AIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR = 2,  /* positive nucleus lacks a nearby maximum; informational for a verified scalar BIE held row */
    AIM_DBAS_NUCLEUS_WITH_SEVERAL      = 4,  /* several maxima lie near a nucleus; informational after verified scalar BIE ownership */
    AIM_DBAS_NO_ROOM                   = 8,  /* required output rows exceed max_basins */
    AIM_DBAS_UNCONVERGED_BASIN         = 16, /* some basin misses its requested numerical tolerance */
    AIM_DBAS_FLOW_FALLBACK              = 32  /* BK did not converge; ray fallback supplied output; informational on success */
};

typedef struct aim_density_basins_report {
    int32_t status_flags;               /* OR of enum aim_density_basins_flag */
    int32_t n_attractors;               /* maxima listed by the search */
    int32_t n_nuclear;                  /* of those, within 0.3 bohr of a nucleus */
    int32_t n_non_nuclear;
    int32_t n_basins;                   /* result rows written, including held nuclei; may exceed n_attractors; 0 on refusal */
    int32_t n_nuclei_without_attractor;
    int32_t n_nuclei_with_several;
    int32_t n_unconverged_basins;
    double  sum_N;                      /* over the basins written */
    double  n_electrons;                /* aim_wfn_nelec */
    double  closure_residual;           /* sum_N - n_electrons, as computed (0 when n_basins is 0) */
    double  sum_L;
    double  max_abs_L;
    aim_cp_search_report search;      /* of the critical-point search */
} aim_density_basins_report;

/* Additional evidence for aim_integrate_density_basins_flow_bounded_source.
 * source_cell_respected is 1 only if every density callback used by the
 * critical-point search and basin integration stayed inside the supplied
 * closed cell; critical_point_search_box_fits_cell records the stricter
 * critical-point-box preflight. certified_omitted_population_abs_bound is supplied by the
 * caller and must bound the integral of |rho| over every part omitted by the
 * finite cell or the density cutoff. population_error_budget_satisfied also
 * requires each basin's embedded population estimate plus that certified tail
 * bound to fit the effective population tolerance. The embedded integration
 * estimates remain estimates, not rigorous bounds on unresolved angular
 * regions. No population is normalized or corrected by this entry point. */
typedef struct aim_bounded_density_basins_report {
    aim_density_basins_report flow;
    double source_cell_lo_bohr[3];
    double source_cell_hi_bohr[3];
    double certified_omitted_population_abs_bound;
    int32_t source_cell_respected;
    int32_t critical_point_search_box_fits_cell;
    int32_t population_error_budget_satisfied;
} aim_bounded_density_basins_report;

/* Per-basin Biegler–König natural-flow result. The natural atom is the same
 * density-gradient basin used by the other AIM integrators; beta_radius is
 * the inner sphere from which the flow coordinates cover its exterior. Radial
 * beta-core quadrature and angular patches adapt independently; non-nuclear
 * basins start with a finer polar partition. The reported error components
 * are embedded estimates over completed streams, not certified bounds on
 * missed launch regions, angular destination changes, trajectory error, or
 * density-cutoff tails. The multi-attractor Becke fallback compares grids with
 * different angular axes and checks the signed integral of the density Laplacian
 * in each basin against its integrated absolute magnitude.
 * A one-centre s-only density may use its exact spherical
 * symmetry to evaluate one streamline; its angular estimate is then zero by
 * symmetry, and its dipole about the nuclear centre is zero. When streams fail,
 * estimates omit those streams and `n_failed_streams` must be checked. */
typedef struct aim_basin_flow_result {
    int32_t attractor_index;
    int32_t atom_index;                  /* -1 for a non-nuclear attractor */
    int32_t status;                      /* AIM_OK or a basin integration status */
    int32_t converged;                   /* all streams complete and combined scaled radial/angular estimates <= tolerance */
    int32_t launch_samples_passed;       /* sampled outward-gradient and density checks on the beta sphere */
    int32_t n_failed_streams;
    double  nuclear_charge;              /* 0 for a non-nuclear basin */
    double  attractor_xyz[3];
    double  moment_origin_xyz[3];
    double  beta_radius;
    double  N;
    double  q;                            /* nuclear_charge - N */
    double  dipole[3];                    /* -int (r - moment_origin) rho dV */
    double  G;
    double  K;
    double  L;                            /* raw K - G */
    double  estimated_error[6];          /* combined absolute radial-plus-angular estimates: N, dipole x/y/z, G, K */
    double  estimated_angular_error[6];  /* sum of absolute embedded angular-rule differences */
    double  estimated_radial_error[6];   /* angularly integrated absolute GK15/G7 radial differences */
    double  minimum_launch_outward;       /* minimum sampled v.n at the launch sphere */
    double  maximum_flow_parameter;
    int64_t n_streams;
    int64_t n_flow_steps;
    int32_t n_angular_patches;         /* one reduced patch for an exact spherical-density calculation */
} aim_basin_flow_result;

typedef struct aim_basin_flow_options {
    double  density_cutoff;               /* <= 0 selects 1e-12 a.u. */
    double  flow_step_tolerance;           /* <= 0 selects 2e-8 */
    double  population_tolerance;          /* <= 0 selects 5e-5; combined radial/angular target, absolute for N and scaled otherwise */
    int32_t max_angular_patches;           /* <= 0 selects 1024; range 32..4096; a non-nuclear basin needs at least 256 */
    int32_t max_radial_panels;             /* <= 0 selects 1024; range 7..8192; exhausting this budget reports unconverged */
} aim_basin_flow_options;

/* Results are ordered nuclear basins first in atom order, followed by non-nuclear maxima in search order.
 * Budget and tolerance semantics are documented above. The flow calculation writes raw results even on
 * AIM_ERR_CONVERGE. */
AIM_API int32_t aim_integrate_density_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    aim_atom_result *basins_out,       /* [max_basins] */
    aim_basin_report *reports_out,     /* [max_basins], may be NULL */
    aim_density_basins_report *report);

/* Compatibility entry point for the previous adaptive steepest-ascent ray cubature. New whole-molecule
 * calculations should use aim_integrate_density_basins or aim_integrate_density_basins_flow. */
AIM_API int32_t aim_integrate_density_basins_ray(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    aim_atom_result *basins_out,
    aim_basin_report *reports_out,
    aim_density_basins_report *report);

/* Whole-molecule critical-point-ordered ray integration including optional unforced Punctured-Maxwell BIE on nuclear
 * and non-nuclear basins. For a complete supported scalar BIE topology, verified held nuclei are written as empty
 * nuclear rows whose charge is carried by the verified owner basin. Thus n_basins can exceed n_attractors, and
 * max_basins is checked against the exact output-row count. In this route AIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR and
 * AIM_DBAS_NUCLEUS_WITH_SEVERAL are informational when the regional owner mapping verifies every nucleus and maximum;
 * unresolved ownership still returns AIM_ERR_CONVERGE.
 * With compute_bie == 0, the compatibility path and its existing status behavior are unchanged. */
AIM_API int32_t aim_integrate_density_basins_bie(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    int32_t max_basins,
    aim_atom_result *basins_out,
    aim_basin_report *reports_out,
    aim_density_basins_report *report);

/* Integrate every listed (3,-3) maximum with Biegler–König natural-flow
 * coordinates. Critical points are searched internally, ordered nuclear
 * basins first and non-nuclear basins second, and beta launch spheres are
 * chosen from the nearest listed stationary points and other attractors.
 * Output arrays contain raw, unforced values even when the function returns
 * AIM_ERR_CONVERGE. The launch check and angular error estimate are sampled
 * numerical diagnostics; neither certifies topology completeness or absence
 * of unresolved angular destination changes. No population closure correction
 * is applied, but the closure is tested: when the integral of the density is
 * known (a wavefunction that a loader checked against the overlap of its orbitals, with no
 * core densities), a sum of the populations that misses it by more than the sum of the reported errors,
 * population_tolerance, and the density below the cutoff (1e4 electrons per unit of density_cutoff) reports every
 * basin unconverged and returns AIM_ERR_CONVERGE: the estimates are embedded-rule differences and do not see a
 * part of the angular domain that no node of either rule samples (lithium hydride with a maximum in its
 * tail: the hydrogen basin claimed 5e-7 at the default tolerance and lacked 5.3e-5 electrons), and the deficit
 * cannot be given to one basin. The default wrapper then takes the ray path. */
AIM_API int32_t aim_integrate_density_basins_flow(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,   /* [max_basins] */
    aim_density_basins_report *report);

/* Fit the shared interatomic surface to downhill density-gradient paths
 * from a diatomic molecule's bond saddle, then integrate N, the electronic
 * dipoles about the respective nuclei, G and K on both sides. Requires an
 * on-axis saddle joining the two nuclear attractors, Gaussians on the nuclei
 * and a surface that remains single-valued in polar angle at each azimuth
 * on confocal ellipsoids. A topology
 * outside that class returns AIM_ERR_UNSUPPORTED. AIM_ERR_CONVERGE means the
 * surface or quadrature did not resolve to the requested scaled tolerance.
 * Convergence also checks regional K-G and the molecular electron count.
 * estimated_error is the combined successive-grid difference and estimated
 * uncertain-tail contribution. n_streams counts azimuthal surface grid points.
 * The separate BK angular, radial and launch diagnostics do not apply. */
AIM_API int32_t aim_integrate_diatomic_basins(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_cp_search_options *cp_options,
    double tolerance, aim_basin_flow_result basins_out[2], aim_density_basins_report *report);

/* Biegler-Koenig natural-flow integration on an arbitrary aim_density_source
 * (e.g. four-component J^0 or two-component spinor densities). Density,
 * dipole, and volume are integrated; kinetic/energy fields (G, K) are NaN
 * unless a kinetic callback is supplied. */
AIM_API int32_t aim_integrate_density_basins_flow_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,   /* [max_basins] */
    aim_density_basins_report *report);

/* Bounded-domain form for a density source defined only on a closed
 * rectangular cell. The critical-point search box and every later density
 * callback must fit in the cell; a callback outside it returns AIM_ERR_RANGE.
 * The caller must supply a certified upper bound on integral(|rho|) over all
 * density omitted by the cutoff and over the rest of space outside the cell.
 * An invalid bound returns AIM_ERR_ARG; a bound exceeding the effective
 * population tolerance returns AIM_ERR_CONVERGE. The flow's embedded
 * radial/angular differences are still estimates, so the returned report
 * records that limitation instead of claiming a rigorous total error. A
 * context basin guide or kinetic callback makes this entry point unsupported.
 * Results remain raw, and no closure correction or renormalization is applied. */
AIM_API int32_t aim_integrate_density_basins_flow_bounded_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const double source_lo_bohr[3],
    const double source_hi_bohr[3],
    double certified_omitted_population_abs_bound,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,   /* [max_basins] */
    aim_bounded_density_basins_report *report);

/* Optional kinetic energy density callback (G, K) for aim_integrate_density_basins_flow_source.
 * Pass eval = NULL to clear. */
typedef int32_t (*aim_kinetic_eval_fn)(void *user, const double xyz[3], double *scratch, double *G, double *K);

AIM_API int32_t aim_ctx_set_basin_kinetic(
    aim_ctx *ctx,
    aim_kinetic_eval_fn eval,
    void *user,
    aim_int n_scratch);

/* Analytic whole-space contractions of the selected spinor 1-RDM. All outputs
 * are required: population, rest-energy-subtracted Dirac kinetic energy,
 * nuclear attraction of the represented charge density, and its electronic
 * dipole about the origin, in atomic units. Large-component-only states retain
 * the charge observables and return NaN for the unavailable Dirac kinetic energy. */
AIM_API int32_t aim_4c_mol_ref_1e(
    aim_ctx *ctx, const aim_wfx_4c_density *d,
    double *ref_N_out, double *ref_T_out, double *ref_Vne_out, double ref_dipole_out[3]);

/* The local Dirac kinetic density requires both large and small components.
 * A large-component-only state returns AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_wfx_4c_density_as_kinetic_source(
    const aim_wfx_4c_density *density,
    aim_kinetic_eval_fn *eval_out,
    aim_int *n_scratch_out);

/* Spatial Dirac current c psi^dagger alpha psi requires both components.
 * Large-component-only states return AIM_ERR_UNSUPPORTED for current and flux. */
AIM_API int32_t aim_wfx_4c_density_eval_current(
    const aim_wfx_4c_density *density,
    const double xyz_bohr[3],
    double j_out[3]);

AIM_API int32_t aim_wfx_4c_density_eval_current_batch(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    aim_int n_pts,
    const double *xyz_bohr,
    double *j_out3);

/* Explicit symmetry control for the BK path. C1 integrates every searched attractor with mirror sectors disabled.
 * MAXIMAL takes the group of the run's symmetry state: the operations that the certificate of the density (the
 * orbital proof, or the sampling stencil for a density without orbitals) accepts at the run's tolerance (ten times the SCF convergence the state declares, 1e-8 if none, sym.state_tol /
 * --sym-state-tol overriding), and of those the ones that take the searched attractors onto attractors within
 * sym.site_tol, closed to a group. It projects only when the attractors then form matching orbits; otherwise it falls
 * back to the C1 calculation, and the state records the operations it left out. A representative whose stabilizer holds
 * rotations, mirror planes (in any orientation), the inversion or rotoreflections integrates a wedge of it, an exact
 * fundamental domain that is a rectangle of the flow's chart, proved on streams at run time and reduced to the subgroup
 * that holds (to the whole sphere if none does). Scalar outputs are those of the sphere; the dipole vector is projected on
 * the subspace the stabilizer leaves invariant and unfolded to the full basin list; current and tensor fields are outside
 * this certificate. The source basis and
 * wavefunction are not modified.
 * On projected partner rows, launch status, beta radius, maximum flow parameter, minimum launch value, and error
 * estimates are inherited from the representative; stream, step, patch, and failure counts are zero. These partner
 * diagnostics are not independent launch checks or integration estimates.
 * `n_unique_computed_out` reports representative basin-flow integrations started; in C1 or symmetry fallback, each
 * basin is its own representative. A representative that fails its sampled launch check is not counted. */
AIM_API int32_t aim_integrate_density_basins_flow_sym(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t sym_mode,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,   /* [max_basins] */
    aim_density_basins_report *report,
    int32_t *n_unique_computed_out);

enum aim_pair_op_kind {
    AIM_PAIR_OP_COULOMB     = 0,
    AIM_PAIR_OP_ERF_COULOMB = 1,
    AIM_PAIR_OP_YUKAWA      = 2
};

/* The pair operator uses the ordered diagonal 2-RDM convention
 * rho2(r1,r2) = rho(r1) rho(r2) + sum_m lambda_m g_m(r1) g_m(r2).
 * `compute_2rdm` requires available pair data and returns AIM_ERR_UNSUPPORTED
 * when the wavefunction does not determine rho2. Pair outputs carry no 1/2:
 * when assembling electron-electron energy from an A<=B table, use a half
 * factor on A==B entries and count each A<B entry once. */
typedef struct aim_superbasin_op_options {
    int32_t op_kind;
    double  op_param;
    double  persistence_tol;
    double  atom_capture_bohr;
    int32_t compute_exact; /* compute the sampled exact one-body Hartree-product estimate */
    int32_t compute_2rdm;  /* also integrate the available ordered 2-RDM, including cumulant modes */
    const aim_multipole_approx_density_options *approx_options;
    const aim_cp_search_options *cp_options;
    const aim_basin_flow_options *flow_options;
} aim_superbasin_op_options;

typedef struct aim_superbasin_op_pair {
    int32_t superbasin_maximum_a;
    int32_t superbasin_maximum_b;
    double  n_elec_a;
    double  n_elec_b;
    double  approx_approx_val;
    double  approx_poisson_val;
    double  exact_val;       /* sampled exact 1-RDM Hartree-product estimate; NAN unless compute_exact */
    double  pair_2rdm_val;   /* sampled ordered 2-RDM integral without 1/2; NAN unless compute_2rdm */
    int64_t n_pts_a;
    int64_t n_pts_b;
} aim_superbasin_op_pair;

AIM_API int32_t aim_superbasin_pair_operator(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_multipole_approx_density *approx_density,
    const aim_superbasin_op_options *options,
    int32_t max_pairs,
    aim_superbasin_op_pair *pairs_out,
    int32_t *n_superbasin_maxima_out,
    int32_t *n_pairs_out);

/* Flat form with default search options: basins_out14[14 * max_basins] as rows of aim_integrate_basins_flat,
 * centers_out3[3 * max_basins], reports_out9[9 * max_basins]; summary_out14 = {status_flags, n_attractors, n_nuclear,
 * n_non_nuclear, n_basins, n_nuclei_without_attractor, n_nuclei_with_several, n_unconverged_basins, sum_N,
 * n_electrons, closure_residual, sum_L, max_abs_L, search.status_flags} */
AIM_API int32_t aim_integrate_density_basins_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    double *basins_out14,
    double *centers_out3,
    double *reports_out9,
    double *summary_out14);

/* One direction (unit vector dir3) from the nucleus of an atom, integrated over all of its in-basin segments, per
 * steradian: out11 = {N, dx, dy, dz, volume, G, K, V_BIE, radial error of N, of K - G, of G + V_BIE}. No flag says
 * that the segments of the ray were left unresolved. */
AIM_API int32_t aim_ray_basin_integrals(
    const aim_wfn *wfn,
    int32_t atom,
    const double *dir3,
    double tol_N,
    double tol_E,
    int32_t compute_bie,
    double *out11);

/* atom_out14 as one row of aim_integrate_basins_flat; report_out9: the members of aim_basin_report in order */
AIM_API int32_t aim_integrate_atom_adaptive_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_bie,
    double *atom_out14,
    double *report_out9);

/* All atoms, adaptive in angle and radius to tol_N electrons and tol_L hartree per atom (with tol_E = 3e-3). The atoms
 * that the symmetry state of the run maps onto one another are integrated once, and the others are that atom carried
 * by the operation (no samples of their own: n_points is 0 in errors_out); with --symmetry off (sym.mode off) every atom
 * is integrated by itself. */
AIM_API int32_t aim_integrate_basins_tol(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double tol_N,
    double tol_L,
    int32_t compute_bie,
    aim_atom_result *atoms_out,
    aim_basin_error *errors_out);

/* Result of Bounded-Ball 2D Chebyshev-Fourier Zero-ODE IAS + Gauss-Maxwell Flux Solver */
typedef struct aim_zero_ode_ias_result {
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
    int32_t mirror_exact;      /* 1 if closed-form mirror disk used, 0 otherwise; from 0.0.2 taken when the symmetry state certifies a mirror exchanging the two atoms */
} aim_zero_ode_ias_result;

/* Zero-ODE 2D Chebyshev-Fourier IAS Collocation + Bounded-Ball Gauss-Maxwell Surface Flux:
 * Solves nabla(rho) . n_out == 0 algebraically on S_{cup|other} cap B_{R_ball}(R_cup) via
 * analytical-Hessian Gauss-Newton collocation, closes partial(Omega_cup cap B_{R_ball}) with the analytical
 * spherical cap on S_{R_ball}, and computes Q(Omega_cup) & N(Omega_cup) from 2D Boys-Hermite electric flux
 * (0 ODEs, 0 3D pts). Up to 1.7.0 a symmetric diatomic took the exact mirror disk in 0 iterations once the density
 * agreed at two points; in 1.7.1 the disk was never taken, because that symmetry was not proven; from 0.0.2 it is taken
 * when the symmetry state of the run (a certificate of the whole density, not two points) certifies a mirror that
 * exchanges the two atoms.
 * A pair whose bond path does not join its two atoms (a density maximum between the nuclei, as the non-nuclear one
 * midway in Li2, or a third atom on the segment) has no single surface between them. Since 1.7.1 it is refused with
 * AIM_ERR_UNSUPPORTED and res_out zeroed: the bond path of the saddle found must end at both atoms; and when the
 * density at the 25 points of the segment that the bond point is sought on has two minima or more, the pair is
 * refused before any saddle is chosen (25 points can miss a narrow maximum; the bond path then decides). Where the
 * search for a bond saddle runs and finds none, as for the para carbons of benzene, the status is AIM_ERR_CONVERGE
 * (-6) instead (1.7.0 answered those from the ring point). A density or field evaluation that cannot allocate its
 * scratch gives AIM_ERR_NOMEM. 1.7.0 gave Li2 the mirror disk with AIM_OK. */
AIM_API int32_t aim_ias_gauss_maxwell_zero_ode(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    aim_zero_ode_ias_result *res_out);

AIM_API int32_t aim_ias_gauss_maxwell_zero_ode_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    double *out_flat15);

/* Zero-ODE 2D Chebyshev-Fourier IAS + 4c Relativistic Current Flux (j = c psi^dagger alpha psi).
 * Fills geom.{bcp_xyz, bcp_rho, r0_bcp, r_ball, rms_zero_flux_cos, L_defect_2d, ias_area, n_iters, mirror_exact}
 * and leaves electric-flux fields geom.{flux_ias, flux_cap, Q_net, N_elec} as NaN. */
typedef struct aim_4c_ias_flux_result {
    aim_zero_ode_ias_result geom;
    double j_flux_ias;      /* int_{IAS cap B_R} j . n_out dS (cup -> other, a.u.) */
    double j_flux_cap;      /* int_{S_R cap Omega_cup} j . n_out dS */
    double j_flux_total;    /* j_flux_ias + j_flux_cap (closed-surface stationary conservation check) */
    double j_abs_flux_ias;  /* int_{IAS cap B_R} |j . n_out| dS (a.u.) */
} aim_4c_ias_flux_result;

AIM_API int32_t aim_wfx_4c_ias_current_flux(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    int32_t center_cup,
    int32_t center_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    aim_4c_ias_flux_result *res_out);

enum aim_4c_bie_flags {
    AIM_4C_BIE_COULOMB = 1u << 0,
    AIM_4C_BIE_GAUNT   = 1u << 1,
    AIM_4C_BIE_BREIT   = 1u << 2,
    AIM_4C_BIE_AOM     = 1u << 3
};

typedef struct aim_4c_bie_options {
    uint32_t flags;
    int32_t  horizon_mode;
    int32_t  sym_mode;
    const aim_wfx_4c_density *guide;
    const aim_cp_search_options *cp_options;
    const aim_basin_flow_options *flow_options;
} aim_4c_bie_options;

/* Independent analytic whole-molecule operator expectation in Hartree, including
 * nuclear repulsion. Select exactly one of AIM_4C_BIE_COULOMB (DC),
 * AIM_4C_BIE_GAUNT (DC plus Gaunt), or AIM_4C_BIE_BREIT (DC plus full Breit).
 * The selected state must supply both spinor components and a pair density.
 * AIM_ERR_UNSUPPORTED means an analytic contraction is unavailable. When the contraction is
 * refused for its size (primitive-pair quartets or the dense primitive pair-density matrix)
 * aim_last_error_detail() names the limit that was exceeded; the reference is never replaced
 * by quadrature and the result, when returned, is the exact analytic contraction. */
AIM_API int32_t aim_4c_mol_ref_energy(
    aim_ctx *ctx, const aim_wfx_4c_density *density, uint32_t operator_flag, double *energy_out);

/* Independent analytic whole-molecule energy of the operator the host SCF used, as described by
 * its AIM-WFX-3.0 operator record: the retained Dirac-Coulomb integral classes ((LL|LL),
 * (LL|SS), (SS|SS)), Gaunt when included, nuclear repulsion, and the host small-small model
 * (tabulated LVCORR charges). AIM_ERR_UNSUPPORTED when the record is absent or names a model
 * AIM cannot reproduce, or when an analytic contraction is unavailable. */
AIM_API int32_t aim_4c_mol_ref_energy_native(
    aim_ctx *ctx, const aim_wfx_4c_density *density, double *energy_out);

/* The four analytic molecular terms of the native operator, ordered one_electron (T + V_ne),
 * nuclear_repulsion, two_electron (retained classes, + Gaunt), small_small_model. A term AIM
 * cannot evaluate for this record is NAN and the call returns AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_4c_mol_ref_native_terms(
    aim_ctx *ctx, const aim_wfx_4c_density *density, double terms_out[4]);

typedef struct aim_4c_atom_bie {
    int32_t atom_index;
    int32_t converged;
    double  nuclear_charge;
    double  center[3];
    double  N;
    double  q;
    double  dipole[3];
    double  volume;
    double  T_dirac;
    double  V_ne_self;
    double  V_ne_other;
    double  V_ne_total;
    double  V_nn_half;
    double  V_ee_coulomb_hartree;
    double  V_ee_coulomb_xc;
    double  V_ee_coulomb_total;
    double  V_ee_gaunt_hartree;
    double  V_ee_gaunt_xc;
    double  V_ee_gaunt_total;
    double  V_ee_breit_retard_hartree;
    double  V_ee_breit_retard_xc;
    double  V_ee_breit_retard_total;
    double  V_ee_breit_total;
    double  E_coulomb;
    double  E_dcg;
    double  E_dcb;
    double  lambda_loc;
    /* Native host operator (appended in 0.0.2). The Dirac-Coulomb pair energy splits into
     * integral classes by spinor component: (LL|LL), (SS|SS) and the cross class (LL|SS).
     * A block a host did not need is NAN. V_ee_native is the two-electron energy of the
     * operator the host SCF used (its retained classes plus Gaunt when included);
     * V_ss_model_half is half of this atom's pair terms of the host model that replaces
     * dropped (SS|SS) integrals (DIRAC LVCORR: q_A q_B / R_AB of small-component atomic
     * charges; a model term, not a density integral). E_native = T_dirac + V_ne_total +
     * V_nn_half + V_ee_native + V_ss_model_half. All are NAN when the native operator is
     * unknown or unsupported (see aim_4c_bie_report.native_status). */
    double  V_ee_coulomb_ll_hartree;
    double  V_ee_coulomb_ll_xc;
    double  V_ee_coulomb_ss_hartree;
    double  V_ee_coulomb_ss_xc;
    double  V_ee_coulomb_ls_total;
    double  V_ee_native;
    double  V_ss_model_half;
    double  E_native;
    /* K3 (CONVENTIONS.md): 0 for a basin; h > 0 for a nucleus with no attractor of its own that lies in the basin of
     * row h - 1, whose nuclear terms (V_nn_half, V_ss_model_half and the energies that contain them) are on that basin;
     * h < 0 for a nucleus that no basin could be shown to contain. As aim_atom_result.host_basin. */
    int32_t host_basin;
} aim_4c_atom_bie;

typedef struct aim_4c_bie_report {
    int32_t xc_tier;
    int32_t n_atoms;
    int32_t n_basins;
    int32_t n_unconverged_basins;
    int32_t n_sample_points;
    int32_t finite_nucleus;            /* 1 when any nucleus has Gaussian exponent zeta > 0, else 0 */
    int32_t closure_verified;          /* 1 when all automatic whole-molecule closure tolerances pass, else 0 */
    double  sum_N;
    double  sum_T_dirac;
    double  sum_V_ne;
    double  sum_V_nn;
    double  sum_V_ee_coulomb;
    double  sum_V_ee_gaunt;
    double  sum_V_ee_breit_retard;
    double  sum_V_ee_breit_total;
    double  sum_E_coulomb;
    double  sum_E_dcg;
    double  sum_E_dcb;
    double  sum_lambda_plus_half_delta;
    double  sum_dipole[3];             /* sum_b (d_b - N_b R_b): basin sum of electronic dipole -int r rho dV */
    double  ref_N;                     /* analytical molecular primitive trace Tr(D S) */
    double  ref_T_dirac;               /* analytical molecular primitive trace Tr(D T_Dirac) */
    double  ref_V_ne;                  /* analytical molecular primitive trace Tr(D V_ne) under active nuclear model */
    double  ref_dipole[3];             /* analytical molecular electronic dipole -int r rho dV */
    double  ref_energy_total;          /* WFX state energy (<State Ensemble Metadata>) or <Energy = ...>, NAN if absent */
    double  closure_residual_N;        /* sum_N - ref_N */
    double  closure_residual_T_dirac;  /* sum_T_dirac - ref_T_dirac */
    double  closure_residual_V_ne;     /* sum_V_ne - ref_V_ne */
    int32_t ref_V_ee_exact_analytical; /* 1 when whole-molecule V_ee reference is exact analytical ERI, 0 when independent adaptive fuzzy Becke reference */
    double  ref_V_ee_coulomb;          /* whole-molecule 2e Coulomb energy reference (Hartree + XC/cumulant) */
    double  ref_V_ee_gaunt;            /* whole-molecule 2e Gaunt energy reference */
    double  ref_V_ee_breit_retard;     /* whole-molecule 2e Breit retardation energy reference */
    double  ref_V_ee_breit_total;      /* whole-molecule 2e total Breit (Gaunt + retardation) reference */
    double  closure_residual_V_ee_coulomb;       /* sum_V_ee_coulomb - ref_V_ee_coulomb */
    double  closure_residual_V_ee_gaunt;         /* sum_V_ee_gaunt - ref_V_ee_gaunt */
    double  closure_residual_V_ee_breit_retard;  /* sum_V_ee_breit_retard - ref_V_ee_breit_retard */
    /* Native host operator (appended in 0.0.2). native_status: 1 evaluated; 0 unknown (no host
     * operator description); -1 unsupported (the host model cannot be reproduced, e.g. Mulliken
     * small-component charges not exported); native_reason names the cause. */
    int32_t native_status;
    char    native_reason[64];
    char    native_operator[48];        /* e.g. "4C-DC[LL+LS]+LVCORR_TABULATED" */
    int32_t native_classes[4];          /* LL, SL, SS, Gaunt flags from the host; -1 unknown */
    char    native_ss_model[32];
    double  sum_V_ee_native;
    double  sum_V_ss_model;             /* full model energy (sum over atom pairs) */
    double  sum_E_native;
    double  ref_V_ee_coulomb_ll;        /* analytic (LL|LL) block, NAN when not evaluated */
    double  ref_V_ee_coulomb_ss;        /* analytic (SS|SS) block, NAN when not evaluated */
    double  ref_V_ee_native;            /* analytic molecular native two-electron energy */
    double  ref_E_native;               /* analytic molecular native energy, independent of the partition */
    double  closure_residual_E_native;  /* sum_E_native - ref_E_native */
    double  host_ss_model_energy;       /* host value of the model energy, NAN if absent */
    double  host_native_total;          /* host manifest total energy, NAN if absent */
    double  native_minus_host;          /* ref_E_native - host_native_total */
    /* Term-by-term comparison with the host energy manifest, in the order one_electron (T + V_ne),
     * nuclear_repulsion, two_electron (retained SCF classes, plus independently declared full Gaunt and,
     * for a qualified DCB record, Breit retardation), small_small_model. AIM terms
     * are analytic molecular values; NAN where AIM cannot evaluate the term or the host omits it.
     * native_unevaluated lists nonzero host terms AIM does not evaluate (comma separated). */
    double  native_term_aim[4];
    double  native_term_host[4];
    int32_t native_state_matches;       /* 1 host manifest describes the analysed state, 0 not, -1 no manifest */
    char    native_unevaluated[96];
} aim_4c_bie_report;

/* Needs large and small spinor components. max_atoms must cover all nuclear
 * rows plus any non-nuclear attractors found, otherwise AIM_ERR_RANGE is
 * returned. A local integration failure returns AIM_ERR_CONVERGE with raw
 * populated rows and their convergence flags. */
AIM_API int32_t aim_wfx_4c_bie(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    const aim_4c_bie_options *options,
    int32_t max_atoms,
    aim_4c_atom_bie *atoms_out,
    double *delta_ab_out,
    aim_4c_bie_report *report_out);

/* Compatibility basin entry point returning adaptive ray-integrated basins
 * without interatomic surface reconstruction artifacts. */
AIM_API int32_t aim_integrate_basins_zero_ode(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    aim_atom_result *atoms_out,
    double *summary_out4);

AIM_API int32_t aim_integrate_basins_zero_ode_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    double *atoms_flat_out,
    double *summary_out4);

#ifdef __cplusplus
}
#endif

#endif /* AIM_BASIN_H */

/* include/aim/diagnostics.h */
/*
 * aim/diagnostics.h — Explicit probability-current and force diagnostics
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_DIAGNOSTICS_H
#define AIM_DIAGNOSTICS_H


#ifdef __cplusplus
extern "C" {
#endif

/* Non-owning Cartesian IAS patch in bohr. The ordered vertex indices
 * of each triangle define its signed normal by the right-hand rule. This is an
 * input winding convention, not a certificate that the surface is outward,
 * closed, or complete for any physical basin. A scene IAS mesh is an open patch.
 *
 * For a moving boundary, provide vertex_velocity_bohr_per_au as [3*n_vertices]
 * and select AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY. Velocities are linearly
 * interpolated over each triangle. Otherwise explicitly select a stationary
 * boundary or leave the boundary motion unspecified; a single field frame does
 * not imply a stationary boundary. */
typedef struct aim_diagnostic_surface {
    int32_t n_vertices;
    int32_t n_triangles;
    const double *vertices_xyz_bohr;          /* [3*n_vertices] */
    const int32_t *triangles_idx;             /* [3*n_triangles], ordered winding */
    const double *vertex_velocity_bohr_per_au;/* optional [3*n_vertices] */
    int32_t surface_kind;                     /* enum aim_diagnostic_surface_kind */
    int32_t boundary_motion;                  /* enum aim_diagnostic_boundary_motion */
} aim_diagnostic_surface;

enum aim_diagnostic_surface_kind {
    AIM_DIAGNOSTIC_SURFACE_IAS_PATCH = 1
};

enum aim_diagnostic_boundary_motion {
    AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED = 0,
    AIM_DIAGNOSTIC_BOUNDARY_STATIONARY = 1,       /* explicit caller assertion v_surface = 0 */
    AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY = 2   /* use supplied vertex velocities */
};

enum aim_diagnostic_density_time_mode {
    AIM_DIAGNOSTIC_DENSITY_TIME_UNAVAILABLE = 0,
    AIM_DIAGNOSTIC_DENSITY_TIME_STATIONARY = 1,   /* explicit caller assertion d_t rho = 0 */
    AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK = 2      /* callback supplies d_t rho in atomic units */
};

enum aim_diagnostic_current_operator {
    AIM_DIAGNOSTIC_CURRENT_OPERATOR_SCALAR_PROBABILITY = 1,
    AIM_DIAGNOSTIC_CURRENT_OPERATOR_DIRAC_PROBABILITY = 2
};

enum aim_diagnostic_current_frame {
    AIM_DIAGNOSTIC_CURRENT_FRAME_CARTESIAN_SLICE = 1
};

/* Callback for d(rho)/dt in electrons / (bohr^3 atomic-time). It is required
 * only when density_time_mode is AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK. */
typedef int32_t (*aim_diagnostic_density_dt_fn)(
    void *user, double time_au, const double xyz_bohr[3], double *d_rho_dt_out);

typedef struct aim_diagnostic_current_options {
    double time_au; /* explicit field evaluation time; no time-independent assumption is made */
    int32_t density_time_mode; /* enum aim_diagnostic_density_time_mode */
    aim_diagnostic_density_dt_fn density_dt_eval; /* nullable except in CALLBACK mode */
    void *density_dt_user;
    double absolute_flux_tolerance_e_per_au; /* <= 0 selects 1e-8 electrons/au */
    double absolute_continuity_tolerance_e_per_bohr_au; /* <= 0 selects 1e-8 electrons/(bohr au) */
    double relative_tolerance; /* <= 0 selects 1e-6 */
    int32_t max_refinement_depth; /* <= 0 selects 4 bounded four-way refinement levels */
} aim_diagnostic_current_options;

typedef struct aim_diagnostic_current_result {
    int32_t current_operator; /* enum aim_diagnostic_current_operator */
    int32_t frame_convention; /* enum aim_diagnostic_current_frame; 3D Cartesian slice */
    int32_t boundary_motion; /* enum aim_diagnostic_boundary_motion */
    int32_t density_time_mode; /* enum aim_diagnostic_density_time_mode */
    double time_au;
    double signed_lab_flux_e_per_au;       /* integral j . n dS; sign follows triangle winding */
    double boundary_transport_e_per_au;    /* integral rho v_surface . n dS */
    double signed_relative_flux_e_per_au;  /* lab flux - boundary transport, NaN if unavailable */
    double continuity_surface_rms_e_bohr3_au; /* area-weighted RMS of d_t rho + div(j) sampled on surface */
    double continuity_surface_l1_e_per_bohr_au; /* integral |d_t rho + div(j)| dS over this mesh */
    double lab_flux_error_estimate_e_per_au; /* sum of embedded area-integral differences, not a rigorous bound */
    double boundary_transport_error_estimate_e_per_au; /* NaN if boundary motion is unspecified */
    double continuity_l1_error_estimate_e_per_bohr_au; /* NaN if continuity control is unavailable */
    double mesh_area_bohr2;                /* total area of successfully integrated triangles */
    double absolute_flux_tolerance_e_per_au;
    double absolute_continuity_tolerance_e_per_bohr_au;
    double relative_tolerance;
    int32_t max_refinement_depth;
    int32_t n_triangles_total;
    int32_t n_triangles_integrated;
    int32_t quadrature_converged; /* embedded estimate met all requested tolerances within the depth bound */
    int32_t quadrature_max_depth_reached; /* 1 if any cell reached the configured maximum level */
    int32_t relative_flux_available;
    int32_t continuity_control_available;
    int32_t orientation_is_supplied_winding; /* always 1 on success; outward direction is not certified */
    int32_t outward_orientation_certified;    /* 0 for this open-mesh diagnostic */
    int32_t physical_boundary_coverage_available; /* 0: mesh coverage is not basin-boundary coverage */
    int32_t closed_basin_balance_available;      /* 0: this API does not infer basin closure */
} aim_diagnostic_current_result;

/* Integrate the scalar wavefunction probability current
 * j = Im sum_i n_i psi_i^* grad(psi_i) + rho A/c, or the 4c Dirac probability
 * current j = c psi^dagger alpha psi, over the supplied IAS triangle patch.
 * Only AIM IAS patches are accepted. Each triangle is integrated by a symmetric
 * three-point rule, compared with the four child-triangle rules, and recursively
 * subdivided only when the embedded area-integral difference exceeds tolerance.
 * Defaults are 1e-8 electrons/au absolute flux tolerance, 1e-8 electrons/(bohr au)
 * absolute continuity tolerance, 1e-6 relative tolerance, and four refinement
 * levels. Error estimates are accumulated raw absolute coarse/fine differences;
 * they are not rigorous enclosures and do not measure mesh-geometry error.
 * AIM_ERR_CONVERGE returns the computed result with quadrature_converged=0.
 * Results identify whether the scalar or Dirac probability-current operator
 * was used and record the 3D WFN-Cartesian slice and supplied time in atomic
 * units. A NULL options pointer uses the input state's stored frame time and
 * makes neither a stationary-boundary nor stationary-density assertion.
 * Optional vertex_current_xyz_au_out
 * receives j at each input vertex as [3*n_vertices], in electrons/(bohr^2 au).
 * Fluxes are in electrons/au; continuity surface RMS and L1 use the units in
 * their field names. The output describes only the supplied mesh: no zero-flux
 * closure, basin population balance, or physical surface coverage is inferred.
 *
 * Relative flux is computed only for an explicitly stationary boundary or for
 * supplied vertex velocities. The continuity control is computed only when
 * d(rho)/dt is supplied or the caller explicitly asserts stationary density;
 * it is a surface-sampled local residual, not a closed-volume balance. */
AIM_API int32_t aim_diagnostic_current_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_diagnostic_surface *surface,
    const aim_diagnostic_current_options *options,
    double *vertex_current_xyz_au_out, /* optional [3*n_vertices] */
    aim_diagnostic_current_result *result_out);

AIM_API int32_t aim_diagnostic_current_4c(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    const aim_diagnostic_surface *surface,
    const aim_diagnostic_current_options *options,
    double *vertex_current_xyz_au_out, /* optional [3*n_vertices] */
    aim_diagnostic_current_result *result_out);

enum aim_diagnostic_force_stress_convention {
    AIM_DIAGNOSTIC_FORCE_STRESS_BADER_1990_EQ_6_26 = 1
};

enum aim_diagnostic_force_boundary_convention {
    AIM_DIAGNOSTIC_FORCE_BOUNDARY_INSTANTANEOUS_RHO_ZERO_FLUX = 1
};

enum aim_diagnostic_force_balance_law {
    AIM_DIAGNOSTIC_FORCE_BALANCE_WHOLE_SPACE_STRESS_DECAY = 1
};

enum aim_diagnostic_force_frame_convention {
    AIM_DIAGNOSTIC_FORCE_FRAME_WFN_CARTESIAN_SNAPSHOT = 1
};

/* One raw regional volume integral of the point field F_a = -d_b sigma_ab.
 * force_au is in atomic units of force (hartree/bohr); no factor of 1/2 or
 * boundary rescaling is applied. The basin index follows the Biegler–König
 * result ordering: nuclear basins in atom order, then non-nuclear attractors. */
typedef struct aim_ehrenfest_force_basin {
    int32_t attractor_index;
    int32_t atom_index; /* -1 for a non-nuclear attractor */
    int32_t flow_status;
    int32_t converged;
    int64_t n_quadrature_points;
    double attractor_xyz[3]; /* Cartesian bohr; permits exact mapping to stored topology */
    double force_au[3];
} aim_ehrenfest_force_basin;

typedef struct aim_ehrenfest_force_report {
    int32_t n_basins;
    int32_t n_unconverged_basins;
    int32_t flow_status;
    int32_t stress_convention; /* enum aim_diagnostic_force_stress_convention */
    int32_t boundary_convention; /* enum aim_diagnostic_force_boundary_convention */
    int32_t balance_law; /* enum aim_diagnostic_force_balance_law */
    int32_t frame_convention; /* enum aim_diagnostic_force_frame_convention */
    int32_t independent_molecular_balance_available;
    int32_t force_quadrature_error_available; /* 0: the BK estimator does not estimate this observable */
    int32_t moving_boundary_terms_available; /* 0: this is a volume force on one instantaneous slice */
    int64_t n_quadrature_points;
    double electron_population_residual; /* sum of rho-basin populations minus wfn electron count */
    double basin_sum_au[3]; /* deterministic sum of the unmodified regional force integrals */
    double molecular_reference_au[3]; /* analytic whole-space integral; zero by stress decay at infinity */
    double balance_residual_au[3]; /* basin_sum_au - molecular_reference_au */
} aim_ehrenfest_force_report;

/* Integrate the existing scalar rho-basins' sampled quadrature nodes against
 * the pointwise Bader quantum-stress force F_a = -sum_b d_b sigma_ab. The
 * stress convention is sigma_ab = (1/2) sum_i n_i Re[psi_i* d_ab psi_i -
 * (d_a psi_i)* d_b psi_i], using ordinary Cartesian derivatives as in
 * aim_eval_observables_batch. sigma is in hartree/bohr^3, F in
 * hartree/bohr^4, and each regional force integral in hartree/bohr. Frame is
 * the WFN Cartesian snapshot, with coordinates in bohr.
 *
 * The partition is the instantaneous scalar rho zero-flux partition
 * (grad(rho).n = 0). No moving-boundary term is included or implied. The
 * independent molecular balance is the exact whole-space divergence law
 * integral(-div sigma) = -lim_(R->infinity) integral_(S_R) sigma.n dS = 0;
 * finite Gaussian scalar states without EDF or external electromagnetic/gauge
 * data have vanishing stress at infinity. Raw regional values are retained,
 * including on AIM_ERR_CONVERGE. The BK error estimator does not control this
 * force observable, so no force-specific regional error bound is claimed.
 *
 * Real and complex scalar orbitals are evaluated by the existing point API.
 * EDF, external field/gauge frames, and 2c/4c spinor stress operators are not
 * represented by that scalar stress and return AIM_ERR_UNSUPPORTED. `ctx` may
 * be NULL for serial basin integration. cp_options and flow_options may be
 * NULL to select the existing defaults. `max_basins` is the output capacity;
 * results use the Biegler–König order documented above. */
AIM_API int32_t aim_diagnostic_ehrenfest_force_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_ehrenfest_force_basin *basins_out,
    aim_ehrenfest_force_report *report_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_DIAGNOSTICS_H */

/* include/aim/h5.h */
/*
 * aim/h5.h — AIM HDF5 Format (aim_h5 v1.0, default .h5 / .aimh5) HDF5 container, libver, locking,
 * multi-molecule, /integrals, /approx_density, /aim & /aim/debug traced paths
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_H5_H
#define AIM_H5_H


#ifdef __cplusplus
extern "C" {
#endif

/* aim_h5 v1.0 HDF5 binary storage standard (CONVENTIONS.md Section 4.8).
 * aim_has_hdf5() returns 1 if libaim was compiled with HDF5 support, 0 otherwise.
 * aim_is_h5_file() checks HDF5 magic bytes and, when HDF5 is available, root attribute format="aim_h5".
 * When HDF5 is disabled, aim_wfx_to_h5 / aim_h5_to_wfx return AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_has_hdf5(void);
AIM_API int32_t aim_is_h5_file(const char *path);
/* Import a WFX, a classic or Wide .wfn, or a Molden file (CONVENTIONS.md, "Molden Import and Its Convention Guard"; the container then
 * holds /system/import_record) into an AIM-H5 container. */
AIM_API int32_t aim_wfx_to_h5(const char *wfx_path, const char *h5_path);
AIM_API int32_t aim_h5_to_wfx(const char *h5_path, const char *wfx_path);

/* HDF5 file-format compatibility bounds (H5Pset_libver_bounds). Default is (V110, V110) so files written on
 * HDF5 2.x remain readable by HDF5 >= 1.10 readers. */
typedef enum aim_h5_libver {
    AIM_H5_LIBVER_V18    = 1,
    AIM_H5_LIBVER_V110   = 2,
    AIM_H5_LIBVER_V112   = 3,
    AIM_H5_LIBVER_V114   = 4,
    AIM_H5_LIBVER_LATEST = 5
} aim_h5_libver;

AIM_API int32_t aim_h5_set_libver(int32_t low_bound, int32_t high_bound);
AIM_API int32_t aim_h5_get_libver(int32_t *low_bound_out, int32_t *high_bound_out);
AIM_API int32_t aim_h5_get_file_libver(
    const char *h5_path, int32_t *low_bound_out, int32_t *high_bound_out);

/* Process-wide recursive mutex serializing all libhdf5 access ("one thread access at a time"). */
AIM_API void aim_h5_io_lock(void);
AIM_API void aim_h5_io_unlock(void);

/* Multi-molecule calculation project containers (/project + /molecules/<mol_id>/...) alongside
 * "path/to/project.aimh5#mol_id" addressing accepted by aim_wfn_load_file, aim_wfx_4c_density_load_state,
 * and all aim_h5_* functions. */
AIM_API int32_t aim_h5_project_create(const char *h5_path, const char *project_title);
AIM_API int32_t aim_h5_molecule_count(const char *h5_path, int32_t *count_out);
AIM_API int32_t aim_h5_molecule_id(
    const char *h5_path, int32_t mol_index, int32_t id_capacity, char *mol_id_out);
AIM_API int32_t aim_h5_set_active_molecule(const char *h5_path, const char *mol_id);
AIM_API int32_t aim_h5_get_active_molecule(
    const char *h5_path, int32_t id_capacity, char *mol_id_out);
AIM_API int32_t aim_h5_add_wfx_molecule(
    const char *h5_path, const char *mol_id, const char *wfx_path);
AIM_API int32_t aim_h5_add_wfn_molecule(
    const char *h5_path, const char *mol_id, const aim_wfn *wfn, const char *title);
AIM_API int32_t aim_h5_extract_molecule_wfx(
    const char *h5_path, const char *mol_id, const char *wfx_out_path);
AIM_API aim_wfn *aim_h5_load_molecule(
    const char *h5_path, const char *mol_id, double *ortho_err_out, int32_t *status_out);
/* Load a selected density-only native MADNESS MRA snapshot from /fields/native_mra. The returned immutable handle
 * owns its coefficients and must be released with aim_native_mra_density_destroy. state_id must match the sole
 * selected, solved, converged record. AIM_ERR_UNSUPPORTED means the schema or a declared physical capability is not
 * supported; AIM_ERR_PARSE means the recorded tree or metadata is malformed. Without HDF5 this returns unsupported. */
AIM_API aim_native_mra_density *aim_h5_load_native_mra_density(
    const char *h5_path, int64_t state_id, int32_t *status_out);
AIM_API int32_t aim_h5_run_all_molecules(
    aim_ctx *ctx, const char *h5_path, int32_t compute_bie, int32_t populate_integrals,
    int32_t *n_done_out);

typedef struct aim_h5_int1e {
    const char   *basis_space;        /* "unrolled_primitives", "contracted_ao", "mo", "spinor" */
    const char   *provider;           /* nullable */
    int32_t       n_basis;
    double        core_energy_hartree; /* NAN if unset */
    const double *overlap;            /* nullable [n_basis * n_basis] */
    const double *kinetic;            /* nullable [n_basis * n_basis] */
    const double *nuclear_attraction; /* nullable [n_basis * n_basis] */
    const double *ecp;                /* nullable [n_basis * n_basis] */
    const double *core_hamiltonian;   /* nullable [n_basis * n_basis] */
    const double *fock;               /* nullable [n_basis * n_basis] */
    const double *multipole_origin;   /* nullable [3] bohr */
    const double *dipole;             /* nullable [3 * n_basis * n_basis] */
    const double *quadrupole;         /* nullable [6 * n_basis * n_basis] */
} aim_h5_int1e;

AIM_API int32_t aim_h5_write_int1e(const char *h5_path, const aim_h5_int1e *ints1e);
AIM_API int32_t aim_h5_read_core_energy(const char *h5_path, double *core_energy_out);
/* Optional producer total in /system/energy_hartree. This value alone does
 * not identify the Hamiltonian or selected state of an AIM decomposition. */
AIM_API int32_t aim_h5_read_source_energy(const char *h5_path, double *energy_out);
/* Query (out == NULL) or read a 1e integral tensor from /integrals/one_electron (or /integrals/relativistic
 * when matrix_name is "overlap_large", "overlap_small", or "linear_momentum_ls").
 * For 2D [N, N] matrices, *n_comp_out = 1, *n_row_out = N, *n_col_out = N; for 3D [C, R, K], *n_comp_out = C. */
AIM_API int32_t aim_h5_read_int1e_matrix(
    const char *h5_path,
    const char *matrix_name,
    int32_t *n_comp_out,
    int32_t *n_row_out,
    int32_t *n_col_out,
    size_t capacity,
    double *out);

AIM_API int32_t aim_h5_write_eri(
    const char *h5_path,
    const char *basis_space,
    int32_t n_basis,
    double tau,
    int32_t as_sparse_coo,
    const double *eri_dense_chemist);
AIM_API int32_t aim_h5_write_eri_coo(
    const char *h5_path,
    const char *basis_space,
    int32_t n_basis,
    int32_t symmetry_fold,
    double tau,
    aim_int n_nonzero,
    const int32_t *indices_pqrs_0based,
    const double *values_re,
    const double *values_im);
AIM_API int32_t aim_h5_write_cholesky_df(
    const char *h5_path,
    const char *basis_space,
    int32_t n_basis,
    int32_t n_fit,
    double max_residual,
    const double *factors_re);
/* Reconstruct dense chemist [n_basis^4] ERI from "dense", "sparse_coo" (fold 1 or 8), or "cholesky_df".
 * Pass eri_out == NULL to query *n_basis_out. */
AIM_API int32_t aim_h5_read_eri_dense(
    const char *h5_path,
    int32_t *n_basis_out,
    size_t capacity,
    double *eri_out);

AIM_API int32_t aim_h5_write_aom(
    const char *h5_path,
    const char *basis_space,
    int32_t n_basins,
    int32_t n_orb,
    const double *aom_re,
    const double *aom_im);
AIM_API int32_t aim_h5_read_aom(
    const char *h5_path,
    int32_t *n_basins_out,
    int32_t *n_orb_out,
    int32_t *has_im_out,
    size_t capacity,
    double *aom_re_out,
    double *aom_im_out);

/* The status of the AOM-derived outputs that a result file holds (AIM_AOM_STATUS, include/aim/observables.h): one entry per
 * quantity group present: "aom_matrices" (the AOM, /aim/localization/aom and /integrals/atomic_overlap), "localization"
 * (lambda, percent_loc, variance, AOM quadrupoles), "delocalization" (delta, deloc_total), "xc_pairs" (V_xc(A,B)),
 * "aromaticity" (the ring indices), "basin_lambda" (/aim/basins/lambda_loc where it is not NaN) and "four_component_aom"
 * (/aim/bie/4c_lambda_loc and 4c_delta_ab). The status is the string attribute "status" of each dataset, written by whatever
 * wrote the dataset; for a file that does not record it, recorded is 0 and status is that of the library that reads the file.
 * groups_out may be NULL (only *n_groups_out is set); more groups than max_groups are counted, not stored. A file without
 * AOM-derived outputs gives AIM_OK and no groups. AIM_ERR_UNSUPPORTED without HDF5. */
#define AIM_H5_AOM_STATUS_MAX 16
typedef struct aim_h5_aom_status_group {
    char    name[32];       /* the quantity group */
    char    status[96];     /* the status that the file records for it */
    char    datasets[256];  /* the datasets it covers, comma separated, as paths below the molecule group */
    int32_t recorded;       /* 1: the file carries the status attribute; 0: it does not */
} aim_h5_aom_status_group;
AIM_API int32_t aim_h5_read_aom_status(
    const char *h5_path,
    int32_t max_groups,
    aim_h5_aom_status_group *groups_out,
    int32_t *n_groups_out);

/* Compute exact analytical McMurchie-Davidson 1e (S, T, V_ne, H_core = T + V_ne, V_nn) and optional 2e
 * integrals (screened at tau, stored as dense or 8-fold sparse_coo) from wfn into /integrals of h5_path. */
AIM_API int32_t aim_h5_populate_md_integrals(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const char *h5_path,
    int32_t include_2e,
    int32_t as_sparse_coo,
    double tau);

/* -------------------------------------------------------------------------
 * 8b. aim_h5 v1.0 /aim Calculation Project Persistence & End-to-End Driver
 * ------------------------------------------------------------------------- */
typedef struct aim_h5_bie_data {
    int32_t n_atoms;
    int32_t is_four_component;             /* 0 = NR/scalar BIE, 1 = 4c Dirac-Coulomb-(Gaunt/Breit) */
    const double *e_intra;                 /* [n_atoms], may be NULL */
    const double *e_inter_matrix;          /* [n_atoms * n_atoms], may be NULL */
    const double *v_coul_matrix;           /* [n_atoms * n_atoms], may be NULL */
    const double *v_xc_matrix;             /* [n_atoms * n_atoms], may be NULL */
    const double *v_gaunt_matrix;          /* [n_atoms * n_atoms], may be NULL */
    const double *v_breit_retard_matrix;   /* [n_atoms * n_atoms], may be NULL */
    const double *v_nuc_rep_matrix;        /* [n_atoms * n_atoms], may be NULL */
    const aim_4c_atom_bie *atoms_4c;     /* [n_atoms], may be NULL */
    const aim_4c_bie_report *report_4c;  /* may be NULL */
} aim_h5_bie_data;

AIM_API int32_t aim_h5_write_topology(
    const char *h5_path,
    int32_t n_cps,
    const aim_cp *cps,
    const aim_cp_search_report *report_opt);

/* Pass cps_out == NULL to query *n_cps_out (and optionally *report_out). */
AIM_API int32_t aim_h5_read_topology(
    const char *h5_path,
    int32_t *n_cps_out,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report_out);

AIM_API int32_t aim_h5_write_basins(
    const char *h5_path,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    const aim_basin_error *errors_opt,
    int32_t has_bie);

/* Pass NULL for both arrays to query *n_atoms_out (and optionally *has_bie_out).
 * Each requested array must have at least max_atoms entries. */
AIM_API int32_t aim_h5_read_basins(
    const char *h5_path,
    int32_t *n_atoms_out,
    int32_t *has_bie_out,
    int32_t max_atoms,
    aim_atom_result *atoms_out,
    aim_basin_error *errors_out);
/* Integration telemetry for the stored basin table: 1 for the spinor
 * integrator, 0 for scalar. AIM_ERR_UNSUPPORTED when no flag was recorded. */
AIM_API int32_t aim_h5_read_spinor_basin_flag(const char *h5_path, int32_t *spinor_out);
/* Read the basin table's errors_present flag. An unmarked older table
 * returns AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_h5_read_basin_errors_present(const char *h5_path, int32_t *present_out);

/* Source operator selected for the stored four-component basin energy.
 * Returns exactly one of AIM_4C_BIE_COULOMB, AIM_4C_BIE_GAUNT, AIM_4C_BIE_BREIT.
 * AIM_ERR_UNSUPPORTED indicates that no operator was recorded. */
AIM_API int32_t aim_h5_read_4c_energy_operator(const char *h5_path, uint32_t *operator_out);
/* Stored readback for the separately named `punctured_maxwell_field` result. Molecular channel sums and
 * successive-rule differences follow the order below; differences are diagnostics, not certified error bounds.
 * `native_status` is 1 when host and AIM term records are bound and compared, 0 when no host record is present.
 * This record is unavailable when only the partition token was roundtripped without the HDF5 field subgroup. */
enum aim_h5_4c_field_channel {
    AIM_H5_4C_FIELD_N = 0,
    AIM_H5_4C_FIELD_T_DIRAC_SIGNED,
    AIM_H5_4C_FIELD_VNE_ENDPOINT,
    AIM_H5_4C_FIELD_VNE_FIELD,
    AIM_H5_4C_FIELD_C_ENDPOINT,
    AIM_H5_4C_FIELD_C_VOLUME,
    AIM_H5_4C_FIELD_G_ENDPOINT,
    AIM_H5_4C_FIELD_G_VOLUME,
    AIM_H5_4C_FIELD_R_ENDPOINT,
    AIM_H5_4C_FIELD_R_VOLUME,
    AIM_H5_4C_FIELD_B_ENDPOINT,
    AIM_H5_4C_FIELD_B_VOLUME,
    AIM_H5_4C_FIELD_VALUE_COUNT
};
/* Region channels follow the molecular order above. Dipoles are electronic and relative to the owning nucleus.
 * V_ne_endpoint is the electronic source integral. The reciprocal nuclear half is checked separately. */
typedef struct aim_h5_4c_field_region {
    int32_t atom_index;
    double value[AIM_H5_4C_FIELD_VALUE_COUNT];
    double error[AIM_H5_4C_FIELD_VALUE_COUNT];
    double V_nn_field, V_nn_error;
    double V_BIE, E_BIE;
    double dipole[3], dipole_error[3];
} aim_h5_4c_field_region;
enum aim_h5_4c_field_estimator {
    AIM_H5_4C_FIELD_ESTIMATE_RADIAL = 0,
    AIM_H5_4C_FIELD_ESTIMATE_ANGULAR,
    AIM_H5_4C_FIELD_ESTIMATE_TRAJECTORY,
    AIM_H5_4C_FIELD_ESTIMATE_OUTER,
    AIM_H5_4C_FIELD_ESTIMATE_COUNT
};
enum aim_h5_4c_field_region_metadata {
    AIM_H5_4C_FIELD_REGION_HAS_BASIN_ROW = 1u << 0,
    AIM_H5_4C_FIELD_REGION_HAS_DIPOLE_ORIGIN = 1u << 1,
    AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP = 1u << 2,
    AIM_H5_4C_FIELD_REGION_HAS_RADIAL_ERROR = 1u << 3,
    AIM_H5_4C_FIELD_REGION_HAS_ANGULAR_ERROR = 1u << 4,
    AIM_H5_4C_FIELD_REGION_HAS_TRAJECTORY_ERROR = 1u << 5,
    AIM_H5_4C_FIELD_REGION_HAS_OUTER_ERROR = 1u << 6,
    AIM_H5_4C_FIELD_REGION_HAS_CONVERGENCE = 1u << 7
};
enum aim_h5_4c_field_region_convergence {
    AIM_H5_4C_FIELD_REGION_UNAVAILABLE = 0,
    AIM_H5_4C_FIELD_REGION_CONVERGED,
    AIM_H5_4C_FIELD_REGION_UNCONVERGED,
    AIM_H5_4C_FIELD_REGION_INACTIVE,
    AIM_H5_4C_FIELD_REGION_FAILED
};
/* The fixed-region v0.0.4 reader can synthesize the embedded `field` row and
 * basin-row/origin fields for older one- and two-region records. Fields whose
 * metadata was not stored there are marked absent and filled with NaN or -1.
 * General adaptive records store one detail per basin-table row. The four
 * estimator arrays are raw numerical estimates; they are not certified bounds.
 * For a converged adaptive region, n_unconverged counts local radial panels
 * that reached their local depth budget while the summed estimates met the
 * region tolerance. Unresolved accepted ownership forbids convergence. */
typedef struct aim_h5_4c_adaptive_region {
    aim_h5_4c_field_region field;
    int32_t basin_row_index, host_basin, active_region;
    int32_t representative_region_index, symmetry_operation_index;
    int32_t convergence_status, n_unconverged, radial_order, angular_points;
    int64_t n_points;
    uint32_t metadata_flags;
    double dipole_origin[3], symmetry_R[9];
    double estimator_error[AIM_H5_4C_FIELD_ESTIMATE_COUNT][AIM_H5_4C_FIELD_VALUE_COUNT];
    double estimator_V_nn_error[AIM_H5_4C_FIELD_ESTIMATE_COUNT];
    double estimator_dipole_error[AIM_H5_4C_FIELD_ESTIMATE_COUNT][3];
} aim_h5_4c_adaptive_region;
typedef struct aim_h5_4c_field_record {
    uint32_t operator_flag;
    char operator_name[32];
    char kinetic[64];
    char kinetic_convention[64];
    char density_kind[64];
    char method[96];
    char error_estimate_method[128];
    char aom_status[32];
    char aom_reason[128];
    char regional_K2_status[32];
    char J0_selector_M1_status[32];
    char selector_effective_id[32];
    char selector_representation_id[32];
    int32_t selector_registry_marks[5];
    int32_t selector_marks_met;
    int32_t selected_wfx_state, source_root, source_symmetry;
    int32_t closure_verified, error_estimate_certified;
    int32_t radial_order, angular_points, spherical_radial;
    int32_t native_status, native_state_matches;
    int64_t n_points;
    double electron_count, rdm_trace;
    double reference_N, reference_T_dirac, reference_V_ne, reference_dipole[3];
    double reference_E_coulomb, reference_E_dcg, reference_E_dcb;
    double field_E_coulomb, field_E_dcg, field_E_dcb;
    double value[AIM_H5_4C_FIELD_VALUE_COUNT];
    double error[AIM_H5_4C_FIELD_VALUE_COUNT];
    /* Term order: one-electron, nuclear repulsion, two-electron, small-small model. No-manifest records are NaN. */
    double native_host_terms[4], native_aim_terms[4], native_host_minus_aim[4];
    /* The legacy one-region method uses the molecular reference dipole translated to the nucleus (dipole_integrated=0).
     * For two legacy regions the first is integrated and the second is its reflection.
     * The plane residuals are sampled diagnostics, not global bounds.
     * The plane, exterior, reciprocal-endpoint and manifest-total fields
     * are NaN when reading the original single-centre method. */
    int32_t n_regions, dipole_integrated;
    double V_nn_field, V_nn_error, reference_V_nn;
    double plane_max_abs_grad, plane_max_abs_flux, orbital_tolerance;
    double representative_V_nn_beyond_8_bohr, representative_V_ne_symmetric_endpoint;
    double native_host_total;
    /* The inline pair is a complete region payload only when n_regions <= 2.
     * For a general adaptive record, n_regions is authoritative, this legacy
     * pair is NaN, and aim_h5_read_4c_field_regions returns the full table. */
    aim_h5_4c_field_region region[2];
} aim_h5_4c_field_record;
AIM_API int32_t aim_h5_read_4c_field_record(const char *h5_path, aim_h5_4c_field_record *out);
/* Pass regions_out == NULL and capacity == 0 to query n_regions_out. If the
 * supplied capacity is short, return AIM_ERR_RANGE and report the required
 * count without writing the output array. One- and two-region legacy records
 * are exposed with unavailable modern estimator/symmetry metadata. Returns
 * AIM_ERR_UNSUPPORTED when the named field subgroup is absent and AIM_ERR_PARSE
 * when its schema or basin-row mapping is incomplete or inconsistent. */
AIM_API int32_t aim_h5_read_4c_field_regions(
    const char *h5_path, int32_t capacity, aim_h5_4c_adaptive_region *regions_out,
    int32_t *n_regions_out);
/* Native host operator record of a 4c BIE project (/aim/bie/4c_native_*, 4c_*_E_native). status 1:
 * AIM evaluated the operator the host SCF used; 0: the host gave no operator description; -1: its
 * model cannot be reproduced (reason names the cause). term_* follow aim_4c_bie_report.native_term_*.
 * AIM_ERR_UNSUPPORTED when the project has no native record. */
typedef struct aim_h5_4c_native_record {
    int32_t status;
    char    op[48];
    char    reason[64];
    double  host_total;
    double  sum_E_native;
    double  ref_E_native;
    double  native_minus_host;
    double  term_aim[4];
    double  term_host[4];
    int32_t state_matches;
    char    unevaluated[96];
} aim_h5_4c_native_record;
AIM_API int32_t aim_h5_read_4c_native(const char *h5_path, aim_h5_4c_native_record *out);

/* Host energy manifest (/system/native_energy_terms, AIM-WFX-3.0 <AIM Native Energy Terms>):
 * the host's complete decomposition of its total energy for the named state, any number of terms with names of any
 * length. Everything in the struct is owned by it: release it with aim_native_energy_terms_free (after a successful
 * read; a failed read leaves nothing to free). state and identity are the STATE and IDENTITY lines whole, "" when the
 * manifest has none. */
typedef struct aim_native_energy_terms {
    int32_t n_terms;
    char   *state;
    char   *identity;
    char  **names;
    double *values;
} aim_native_energy_terms;
AIM_API int32_t aim_h5_read_native_energy_terms(const char *h5_path, aim_native_energy_terms *out);

/* The functional definition of a Kohn-Sham state (`<AIM Exchange-Correlation Functional Definition>`,
 * /system/xc_definition; CONVENTIONS.md 4.11.14, aim/ks_dft.h). AIM_ERR_UNSUPPORTED when the file has none (or a build
 * without HDF5), AIM_ERR_PARSE when the group is present and malformed. */
AIM_API int32_t aim_h5_read_xc_definition(const char *h5_path, aim_ks_xc_definition *out);
AIM_API void aim_native_energy_terms_free(aim_native_energy_terms *terms);

/* A two-electron approximation a host solved with and declared: density fitting (DF), PARI, MOPARI, FMM, a long-range
 * variant, ADMM, ... AIM evaluates the two-electron energy with exact integrals, so its comparison with a host that
 * approximated it is not a comparison of equals (CONVENTIONS.md 4.4). AIM-WFX-3.0 <AIM Two-Electron Approximation>:
 * one block per approximated component, absent for an exact operator; each block is lines of KEY value, with COMPONENT
 * (COULOMB or EXCHANGE, optional), METHOD, AUXILIARY_BASIS (alias AUX_BASIS: the distinct names of the auxiliary sets,
 * comma separated, or NONE) and ROBUST (1 for a Coulomb-metric fit, 0 for ADMM and FMM); unknown keys are ignored.
 * AIM-H5 /system/two_electron_approximation: n_records, component, method, auxiliary_basis, robust as arrays (LSDalton,
 * and what AIM writes), or method, aux_basis and robust as scalars (BAGEL, PySCF, PyBERTHA); both are read.
 * The declaration is the presence of a block or of the group, whatever it holds: a block with no METHOD, unknown keys
 * or a METHOD of NONE still declares an approximation, so that nothing declared is ever read as exact. Fields the
 * record lacks read as empty (robust -1); the first AIM_TWO_ELECTRON_APPROX_MAX records are returned, n_records
 * counts all of them. AIM_ERR_UNSUPPORTED when the file declares none (an exact operator, or a file written before the
 * record existed). */
#define AIM_TWO_ELECTRON_APPROX_MAX 8
typedef struct aim_two_electron_approximation {
    int32_t n_records;
    char    component[AIM_TWO_ELECTRON_APPROX_MAX][16];
    char    method[AIM_TWO_ELECTRON_APPROX_MAX][32];
    char    auxiliary_basis[AIM_TWO_ELECTRON_APPROX_MAX][96];
    int32_t robust[AIM_TWO_ELECTRON_APPROX_MAX];
} aim_two_electron_approximation;
AIM_API int32_t aim_h5_read_two_electron_approximation(const char *h5_path, aim_two_electron_approximation *out);

/* The one-electron operator a host solved with when it is not the nonrelativistic kinetic energy plus nuclear attraction,
 * named by what the SCF used, which a Hamiltonian label cannot do: a "2C-X2C" label covers the one-electron decoupling
 * of the whole molecule, atom-local corrections added to the nonrelativistic molecular Hamiltonian, and the different
 * screenings of the spin-orbit term, which are different operators (CONVENTIONS.md 4.11.15). AIM-WFX-3.0 <AIM One-Electron
 * Operator>, a block of lines of KEY value; AIM-H5 /system/one_electron_operator, the validated body as a string scalar.
 * Version 1 has the keys VERSION (1), KIND (X2C_ONE_ELECTRON), DECOUPLING (FULL, ALH, ALU, DLH, DLU or FOCK),
 * GLOBAL_PICTURE_CHANGE (1 only when one global pair of picture-change matrices reproduces the operator: never for an
 * atom-local decoupling), SPIN_ORBIT_SCREENING (NONE, SNSO_BOETTGER, SNSO_DC, SNSO_DCB or SNSO_ROW_DEP_DCB),
 * NUCLEAR_MODEL (POINT or GAUSSIAN), C_AU, REST_MASS_SUBTRACTED, TWO_ELECTRON_OPERATOR (NONRELATIVISTIC_COULOMB),
 * TWO_ELECTRON_PICTURE_CHANGE (NONE), OPERATOR_MATCH (HOST_DECLARED) and COMPLETE (0 or 1), and optionally MATRIX_BASIS_ID
 * and MATRIX_FORM, which name an exported operator matrix. A key outside the list, a value outside its vocabulary or a
 * key given twice makes the file unreadable (AIM_ERR_PARSE), because a skipped record reads as an operator the host never
 * described. AIM does not evaluate this operator: it names it in the audit and leaves the one-electron term unresolved.
 * AIM_ERR_UNSUPPORTED when the container declares none. */
typedef struct aim_one_electron_operator {
    int32_t version;
    char    kind[32];
    char    decoupling[16];
    int32_t global_picture_change;
    char    spin_orbit_screening[24];
    char    nuclear_model[16];
    double  c_au;
    int32_t rest_mass_subtracted;
    char    two_electron_operator[40];
    char    two_electron_picture_change[16];
    char    matrix_basis_id[64];  /* empty when no operator matrix is named */
    char    matrix_form[48];      /* empty when no operator matrix is named */
    char    operator_match[24];
    int32_t complete;
} aim_one_electron_operator;
AIM_API int32_t aim_h5_read_one_electron_operator(const char *h5_path, aim_one_electron_operator *out);

/* The quantum species of a multicomponent state (/multicomponent, from <Non-BO Quantum Species>): their number. A state
 * with species has a total energy that includes the species' own terms and their coupling with the electrons, which the
 * electronic energies of AIM (the molecular terms, the basin energies) do not contain, so no energy comparison with a
 * host's total is meaningful until the multicomponent operator is consumed. AIM_ERR_UNSUPPORTED when the container
 * holds no species (an electronic-only state). */
AIM_API int32_t aim_h5_read_species_count(const char *h5_path, int32_t *n_species_out);

/* The record of a foreign-format import that a container holds (/system/import_record: the Molden reader, CONVENTIONS.md,
 * "Molden Import and Its Convention Guard"): AIM_OK with out->present 1 for a container made from such a file, with present 0
 * for any other (an absent record says nothing), AIM_ERR_PARSE for a group that does not read as the record, AIM_ERR_UNSUPPORTED
 * without HDF5, AIM_ERR_IO for a container that cannot be opened. */
AIM_API int32_t aim_h5_read_import_record(const char *h5_path, aim_import_record *out);

/* The theory stamp (CONVENTIONS.md 4.13): the cell of a state in the coordinate space of the theory and the chain of limits
 * and approximations by which the state is reached from the full theory, the Dirac-Maxwell L_chem with the selector
 * Gamma_MC^rel. Both are made from the records the host wrote into the state and from nothing else: presence is read, never a
 * default of a converter, and never, for the terms, the Hamiltonian label. aim_theory_records is that evidence, read from a
 * container by aim_h5_read_theory_records (the container of a WFX or a JSON file is made by aim_wfx_to_h5 or
 * aim_json_import_to_h5 first). A field that a record would fill reads -1, 0 or "" when the record is absent, as its comment
 * says. aim_theory_cell_classify turns the evidence into the stamp and is a pure function of it, so that a state of a corner
 * that no fixture reaches can be classified from a hand-written record set.
 *
 * The stamp has the coordinates corner (rho, gamma_mc, j0, gamma_mc_rel: the field that the theory designates for the state,
 * from its picture and species; the basins of Gamma_MC and Gamma_MC^rel are integrated by `aim mc`, which writes no run
 * record, and `aim run --selector` refuses them by policy, so that a run partitions on rho or J0_space, which `partition`
 * records), picture (nonrel, pauli_2c, x2c_2c, dirac_4c, other), terms, species,
 * pair_density, time and method. Every coordinate or term that no record states is "unrecorded" or is listed in
 * `unrecorded`. partition (the field that the run of the state used, "unrun" for a container with no run), bie (the run's
 * basin-energy status), producer and evidence travel with it. The chain has one step per limit, in the fixed order nuclei,
 * c, picture, ops, twoe, qed, pair, time, basis. AIM_ERR_UNSUPPORTED from a build without HDF5. */
#define AIM_THEORY_SPECIES_MAX 8
typedef struct aim_theory_records {
    int32_t readable;                 /* 1: a container was read; 0: every other field is zero or empty */
    int32_t has_four_component_flag;  /* /system/is_four_component exists (written by aim from the orbitals) */
    int32_t is_four_component;
    int32_t has_spinor_flag;          /* /system/is_spinor exists */
    int32_t is_spinor;
    char    producer[64];             /* the host named by <AIM Extended WFX Version>, else /metadata/producer unless it is the converter ("libaim"); "" when neither */
    char    hamiltonian[48];          /* /system/relativistic_hamiltonian, "" when absent */
    char    model[96];                /* /system/model, "" when absent or empty */
    char    method[96];               /* the method of the selected state of the state catalog (AIM Method), "" when none */
    int32_t n_electrons;              /* /system/n_electrons, -1 when absent */
    double  c_au;                     /* /system/c_au, 0 when absent */
    int32_t c_declared;               /* -1 not known (an AIM-H5 declares its c by its format), 0 the WFX text it holds declares none, 1 it does */
    int32_t has_gaussian_basis;       /* /basis/electronic_scalar or /basis/electronic_large holds primitives */
    int32_t n_primitives;             /* their number, 0 when none */
    int32_t has_integral_classes;     /* /system/two_electron_integral_classes */
    int32_t integral_classes[4];      /* LL, SL, SS, GT */
    int32_t native4c_gaunt;           /* <AIM Native 4C Operator Metadata>: -1 absent, else GAUNT_INCLUDED 0 or 1 */
    int32_t native4c_retardation;     /* -1 absent, else RETARDATION_INCLUDED 0 or 1 */
    int32_t has_one_electron_operator;/* /system/one_electron_operator (4.11.15) */
    int32_t x2c_bare_coulomb;         /* its TWO_ELECTRON_OPERATOR is NONRELATIVISTIC_COULOMB */
    int32_t has_native_terms;         /* /system/native_energy_terms */
    int32_t native_two_electron;      /* the manifest lists a two_electron term */
    int32_t has_two_electron_approximation; /* /system/two_electron_approximation, whatever it holds */
    char    approximation_method[32]; /* its first METHOD, "" when it states none */
    int32_t has_xc_definition;        /* /system/xc_definition (4.11.14) */
    char    xc_name[64];
    char    nuclear_model[16];        /* /geometry/nuclear_charge_model, else the X2C record's NUCLEAR_MODEL: "", POINT or GAUSSIAN */
    int32_t has_field_record;         /* /fields/has_ext_field_frame: an <External Electromagnetic Fields> record exists */
    double  efield_norm;              /* |E| of that record, hartree atomic units */
    double  bfield_norm;              /* |B| of that record */
    int32_t london_giao;              /* /fields/london_giao */
    int32_t pair_unavailable;         /* /system/pair_density_unavailable is 1: the host's records declare no pair density */
    char    xc_functional[48];        /* /system/xc_functional, the <AIM Exchange-Correlation Functional> label; "" when absent */
    int32_t has_core_potential;       /* 1: an ECP (an <EDF> core density, an ECP label); 2: a pseudopotential (/geometry/potential_family); 0: none recorded */
    char    rank1_kind[48];           /* density kind of the rank-one coverage of the selected state, "" when none */
    char    rank2_status[24];         /* status of its electron-electron rank-two coverage, "" when it has none */
    char    rank2_kind[48];           /* the density kind of that coverage (HF_DETERMINANT, CI_UNRELAXED, SCF, ...), "" when it has none */
    int32_t rank2_reconstruction;     /* -1 no record, else full_space_reconstruction_supported of its pair block */
    int32_t active_orbitals;          /* the orbitals of the active space of the selected state, -1 when no record states it: the child of its active-to-parent map, else n_active of the four-component pair block */
    int32_t full_orbitals;            /* the orbitals of the space that it lies in (the parent of the map, else n_spinors), -1 when no record states it */
    int32_t active_electrons;         /* the electrons that are active, -1 when no record states it: the active particles of the record of the electrons */
    int32_t species_mixed_pair;       /* a quantum species carries an electron-nucleus pair 2-RDM */
    int32_t n_species;                /* quantum species besides the electrons (/multicomponent) */
    char    species_symbol[AIM_THEORY_SPECIES_MAX][16];
    double  species_mass_me[AIM_THEORY_SPECIES_MAX]; /* in units of the electron mass */
    char    species_statistics[AIM_THEORY_SPECIES_MAX][12]; /* FERMION or BOSON as recorded, "" when none */
    /* the record of the active space of each quantum species, /system/species_active_spaces (HOST_SYNC_SPEC.md): the orbitals of
     * its whole space and of its active space, its particles and the particles that are active, in the units in which the
     * host counts its orbitals. -1 when the container has no record of the species. The entry of the electrons is read into
     * active_orbitals, full_orbitals and active_electrons. */
    int32_t species_orbitals[AIM_THEORY_SPECIES_MAX];
    int32_t species_active_orbitals[AIM_THEORY_SPECIES_MAX];
    int32_t species_particles[AIM_THEORY_SPECIES_MAX];
    int32_t species_active_particles[AIM_THEORY_SPECIES_MAX];
    int32_t has_velocities;           /* /geometry/nuclear_velocities_au exists */
    int32_t has_frames;               /* /trajectory/has_frames is 1 */
    double  time_au;                  /* /trajectory/time_au, 0 when absent */
    int32_t time_step_index;          /* /trajectory/time_step_index, 0 when absent */
    int32_t has_run;                  /* /aim/status is not "pending": aim ran this container */
    char    selector[32];             /* /aim/selector/effective_id of the run, "" when it has none */
    char    run_status[24];           /* /aim/status: "completed", "refused", ... */
    char    bie_status[32];           /* /aim/bie_status, "" when none */
    char    import_source[24];        /* /system/import_record/source_format ("molden"), "" when the container is no import */
    int32_t import_declared_determinant; /* /system/import_record/declared_determinant: the caller declared the state one Hartree-Fock determinant */
} aim_theory_records;

typedef struct aim_theory_cell {
    int32_t version;                  /* 1 */
    char    corner[16];
    char    picture[16];
    char    terms[192];               /* the terms recorded present, comma separated, some with a :qualifier; "none" */
    char    species[320];             /* symbol:mass_me:statistics, comma separated, electrons first */
    char    pair_density[64];         /* the class, then an optional :qualifier */
    char    time[24];
    char    method[96];
    char    unrecorded[256];          /* the coordinates and terms that no record states, comma separated; "none" */
    int32_t n_unrecorded;
    char    partition[24];            /* the field the run used: rho, j0, gamma_mc, gamma_mc_rel, refused, unrun, unrecorded */
    char    bie[32];                  /* the run's basin-energy status, "unrun" without a run */
    char    producer[64];
    char    evidence[64];             /* the coordinates that rest on a label: picture:label, pair_density:label; "records" if none */
    /* the reduction chain, one string per step in this order (CONVENTIONS.md 4.13.3) */
    char    chain_nuclei[64];         /* clamped(m->inf), quantum(<symbols joined by +>), unrecorded */
    char    chain_c[40];              /* physical, inf(nonrel), <value>(scaled), unrecorded */
    char    chain_picture[40];        /* dirac_4c, x2c_2c(O(a2Z2)), pauli_2c, nonrel, other(<label>), unrecorded */
    char    chain_ops[40];            /* the operators recorded present joined by +, a ? when one is unrecorded */
    char    chain_twoe[32];           /* ri, cholesky, <method>, declared, unrecorded (exact is reserved: no record states it) */
    char    chain_qed[32];            /* none, <terms>, unrecorded */
    char    chain_pair[24];           /* none, model_ks, exact_det, exact_fci, active_2rdm, cumulant, cc_pair, cc_1rdm_only, unrecorded */
    char    chain_time[16];           /* stationary, rt_slice, trajectory */
    char    chain_basis[40];          /* finite(<name>) with the name unrecorded, or unrecorded */
} aim_theory_cell;

/* Read the evidence from the container spec ("file.aimh5" or "file.aimh5#mol"). AIM_ERR_IO or AIM_ERR_PARSE for a file
 * that is not an AIM-H5 container; every record that is absent is read as absent. */
AIM_API int32_t aim_h5_read_theory_records(const char *h5_spec, aim_theory_records *out);
/* The stamp and the chain of the evidence. Total: it fails only for NULL arguments. */
AIM_API int32_t aim_theory_cell_classify(const aim_theory_records *records, aim_theory_cell *out);
/* The THEORY_CELL line of the stamp, without a trailing newline: "THEORY_CELL corner=... picture=... terms=...
 * species=... pair_density=... time=... method=... unrecorded=... partition=... bie=... producer=...". AIM_ERR_RANGE when
 * the line does not fit capacity bytes (it is cut and terminated). */
AIM_API int32_t aim_theory_cell_format(const aim_theory_cell *cell, char *buf, size_t capacity);
/* The THEORY_CHAIN line of the chain, in the same form: "THEORY_CHAIN nuclei=... c=... picture=... ops=... twoe=... qed=...
 * pair=... time=... basis=...". */
AIM_API int32_t aim_theory_chain_format(const aim_theory_cell *cell, char *buf, size_t capacity);
/* aim_h5_read_theory_records followed by aim_theory_cell_classify: the stamp of the container now. */
AIM_API int32_t aim_h5_theory_cell(const char *h5_spec, aim_theory_cell *out);
/* Write the stamp of the container as /aim/theory_cell (one string scalar per coordinate, version, n_unrecorded, and the
 * subgroup chain with one string per step). aim run does this at the end of every run; the group records the stamp of that
 * run and is replaced by the next. */
AIM_API int32_t aim_h5_write_theory_cell(const char *h5_path);
/* Read the group that a run wrote. AIM_ERR_UNSUPPORTED when the container has none (a run before 1.1.1, or no run). */
AIM_API int32_t aim_h5_read_theory_cell(const char *h5_spec, aim_theory_cell *out);

/* Term-by-term comparison of AIM's analytic molecular terms with the host's manifest (CONVENTIONS.md 4.4). aim_terms
 * are AIM's one_electron, nuclear_repulsion, two_electron and small_small_model in hartree; NaN marks a term AIM does
 * not supply. one_electron_reason (nullable) names why the one-electron term is NaN when the declared Hamiltonian has
 * an operator AIM does not evaluate (aim_hamiltonian_one_electron_evaluated); it is reported with the verdict. A
 * residual above 1e-6 hartree fails. A manifest that is absent, or whose total is not the exported state's energy,
 * a nonzero host term outside the four, and a nonzero host term AIM did not supply leave the verdict unresolved and
 * name the term; a term that is compared and fails always fails the verdict. A file that declares a two-electron
 * approximation (aim_h5_read_two_electron_approximation) is not compared in two_electron, which AIM evaluates
 * exactly: that term is reported unresolved with two_electron_reason two_electron_approximation_not_evaluated,
 * whatever the caller supplied, and the other terms are compared as usual; a file that declares none keeps the strict
 * comparison. residual[] is AIM minus host, NaN where the term was not compared. Returns AIM_OK when a verdict was
 * reached. */
#define AIM_NATIVE_TERMS_PASSED 0
#define AIM_NATIVE_TERMS_FAILED 1
#define AIM_NATIVE_TERMS_UNRESOLVED 2
typedef struct aim_native_terms_audit {
    int32_t status;                /* AIM_NATIVE_TERMS_* */
    char    reason[64];            /* nothing was compared: host_energy_manifest_absent; state_energy_absent (the file
                                      states no energy of the exported state); manifest_state_total_absent (the manifest
                                      lists no total); manifest_state_differs_from_exported_state; empty otherwise */
    double  manifest_total;        /* the host's total (NaN when the manifest has none) */
    double  residual[4];           /* AIM minus host; NaN where the term was not compared */
    char    aim_unavailable[96];   /* nonzero host terms AIM did not supply, comma separated */
    char    one_electron_reason[96]; /* copy of the argument when the one-electron term was not supplied */
    char    two_electron_reason[96]; /* two_electron_approximation_not_evaluated when the file declares an approximation */
    char    approximation[96];     /* the declared approximations, comma separated (COULOMB:DF, EXCHANGE:ADMM, ...); empty when exact */
    double  approximation_difference; /* AIM minus host two_electron when the file declares an approximation, for information
                                         only (it is not judged); NaN otherwise or when AIM did not supply the term */
    char    unevaluated[160];      /* nonzero host terms outside the four AIM compares, comma separated */
    double  xc_residual;           /* AIM minus host exchange_correlation (aim_h5_audit_native_terms_ks); NaN when it was not compared */
    double  xc_limit;              /* the limit that residual was held to, hartree; NaN when it was not compared */
} aim_native_terms_audit;
AIM_API int32_t aim_h5_audit_native_terms(
    const char *h5_path, const double aim_terms[4], const char *one_electron_reason, aim_native_terms_audit *out);

/* The same for a Kohn-Sham model (aim/ks_dft.h): xc_term is AIM's semilocal exchange-correlation energy of the state
 * (aim_energy_breakdown.e_xc_semilocal), compared with the host's exchange_correlation term, which is no longer left
 * unevaluated, and two_electron holds J and the exact exchange. The exchange-correlation term is a quadrature and not an
 * analytic integral: it fails when |AIM - host| exceeds xc_limit (hartree), which the caller derives from the
 * quadrature's own error estimate and the host's grid (CONVENTIONS.md 4.11.14). A NaN xc_term, or a manifest with no
 * exchange_correlation term, leaves the term unresolved and named. */
AIM_API int32_t aim_h5_audit_native_terms_ks(
    const char *h5_path, const double aim_terms[4], double xc_term, double xc_limit,
    const char *one_electron_reason, aim_native_terms_audit *out);

/* The symmetry the run used and what it measured (/aim/symmetry): the group of the nuclear frame and the declared
 * fields, the subgroup that the state certifies, the tolerances and where the state tolerance came from, and the
 * residual of every operation. mode: 0 auto, 1 report (certified, every stage computed in C1), 2 off (no certificate).
 * certificate_kind: 0 none, 1 geometry, 2 sampling (a stencil of probe points and a site sentinel; not a proof),
 * 3 orbital (the representation matrices of the occupied space, a proof: the density and what it determines are
 * invariant when the matrix of the operation is unitary there and commutes with the occupations). state_tol_source:
 * 0 default, 1 ten times the SCF convergence that the state declares, 2 set by --sym-state-tol. residual_*: the worst
 * residual of the rejected operations (relative density and gradient for the sampling certificate; for the orbital one
 * the leakage of the occupied space out of itself, a first-order measure that is the sine of the largest principal angle
 * between the space and its image, in worst_rejected_leak, max |U^T U - 1|, the same squared, in worst_rejected_unitary,
 * and the commutator with the occupations in worst_rejected_occupation),
 * ratio the largest residual over the tolerance it was held to.
 * certificate_evaluations is the number of state certificates the run made. AIM_ERR_UNSUPPORTED when the file has no
 * /aim/symmetry (a run before it was written). */
typedef struct aim_h5_symmetry_report {
    int32_t mode;
    int32_t n_found, n_used, n_rejected, n_near_miss;
    int32_t certificate_kind, sentinel, residuals_measured, state_tol_source;
    int32_t n_antiunitary, hamiltonian_pv, closure_repaired;
    int64_t certificate_evaluations;
    double  geom_tol, field_tol, state_tol, site_tol, declared_scf_convergence;
    double  worst_rejected_ratio, worst_rejected_rho, worst_rejected_grad, worst_certified_ratio;
    char    label_found[16];
    char    label_used[16];
    char    summary[768];
    char    not_evaluated[256];
    double  worst_rejected_leak, worst_rejected_unitary, worst_rejected_occupation; /* the orbital certificate (0 for the sampling one) */
    /* the notice (0.0.2): when the certified group is a proper subgroup of the nuclear frame's group and some of the
     * operations it left out miss their tolerance by less than a factor of 100, the state was certified again at
     * notice_tol (the sym.state_tol that admits them) and gave notice_n_used operations of the group notice_group.
     * notice is the sentence the command prints after "NOTICE [SYMMETRY]: "; all of it is empty or 0 when there is no notice. */
    int32_t notice_n_window;  /* rejected operations within a factor of 100 of their tolerance */
    int32_t notice_n_used;    /* operations certified at notice_tol */
    double  notice_ratio;     /* the largest residual over tolerance among them */
    double  notice_tol;       /* --sym-state-tol that certifies them */
    char    notice_group[16];
    char    notice[640];
} aim_h5_symmetry_report;
AIM_API int32_t aim_h5_read_symmetry(const char *h5_path, aim_h5_symmetry_report *out);

/* One operation of the nuclear frame with its verdict (/aim/symmetry/operations). worst_observable: 0 frame/fields,
 * 1 rho, 2 grad rho, 3 Hessian, 4 G, 5 K, 6 current, 7 spin, 8 rho1, 9 pair density, 10 site sentinel, 11 orbital
 * leakage, 12 orbital occupations (residual_leak, residual_unitary, residual_occupation and residual_closure belong to
 * the orbital certificate and are 0 for the sampling one). Pass out == NULL to query the count. */
typedef struct aim_h5_symmetry_op {
    char    name[24];
    double  det;
    int32_t kept, near_miss, lower_bound, worst_observable;
    double  residual_rho, residual_grad, residual_ratio;
    double  residual_leak, residual_unitary, residual_occupation, residual_closure;
} aim_h5_symmetry_op;
AIM_API int32_t aim_h5_read_symmetry_ops(const char *h5_path, int32_t max_ops, aim_h5_symmetry_op *out, int32_t *n_out);

AIM_API int32_t aim_h5_write_bie(
    const char *h5_path,
    const aim_h5_bie_data *bie);

/* The repulsion among external point charges (centres with charge and no basis function; aim_wfn_center_role), which
 * the molecular and the basin energies of the same file omit as the host's energy does: /aim/bie/
 * external_charge_self_energy, the signed sum over pairs of q_k q_l / R_kl in hartree, and n_external_charges.
 * AIM_ERR_UNSUPPORTED when the file records no basin energies (or was written before the term was recorded). */
AIM_API int32_t aim_h5_read_external_charge_self_energy(
    const char *h5_path, double *energy_out, int32_t *n_external_out);

/* Read "e_intra" ([n_atoms, 1]) or any [n_atoms, n_atoms] BIE dataset from /aim/bie.
 * Pass out == NULL to query *n_row_out and *n_col_out. */
AIM_API int32_t aim_h5_read_bie_matrix(
    const char *h5_path,
    const char *name,
    int32_t *n_row_out,
    int32_t *n_col_out,
    size_t capacity,
    double *out);

/* BIE mode for aim_h5_run_project / aim_h5_run_all_molecules:
 *   AIM_H5_BIE_OFF  (0): skip BIE; compute topology, basins, approx_density & traced paths
 *   AIM_H5_BIE_ON   (1): require the selected/canonical BIE route; return AIM_ERR_UNSUPPORTED when its operator or
 *     exact topology is unsupported, and AIM_ERR_CONVERGE when its required convergence evidence is unresolved
 *   AIM_H5_BIE_AUTO (2): compute the canonical punctured-Maxwell BIE when the scalar or four-component route is
 *     supported; otherwise keep topology/populations and record why BIE was unavailable, never substituting the
 *     component-sum comparison partition. AIM_H5_BIE_ON requires the requested route and refuses unsupported input. */
enum aim_h5_bie_mode {
    AIM_H5_BIE_OFF  = 0,
    AIM_H5_BIE_ON   = 1,
    AIM_H5_BIE_AUTO = 2
};

/* Copy raw input WFX `in_wfx_path` (stripping any prior `<AIM ...>` result blocks and `<End of WFX File>`),
 * append `<AIM ...>` output blocks mirroring `/aim` and `/approx_density` from `h5_path` (supports `#mol_id`),
 * and terminate with `<End of WFX File>` into `out_wfx_path` (`in_wfx_path` and `out_wfx_path` may alias). */
AIM_API int32_t aim_wfx_augment_from_h5(
    const char *in_wfx_path, const char *h5_path, const char *out_wfx_path);

/* Load h5_path, run critical-point search + adaptive basin integration (with optional BIE) + optional
 * McMurchie-Davidson integral population (populate_integrals: 0=none, 1=1e, 2=1e+2e), and store results
 * in /aim and /integrals of h5_path. */
AIM_API int32_t aim_h5_run_project(
    aim_ctx *ctx,
    const char *h5_path,
    int32_t compute_bie,
    int32_t populate_integrals,
    int32_t *n_cps_out,
    int32_t *n_atoms_out);

/* /approx_density ("cartoon") Becke multipole cubic-spline model & superlevel persistence merge tree */
AIM_API int32_t aim_h5_write_approx_density(
    const char *h5_path,
    const aim_multipole_approx_density *approx,
    const aim_multipole_approx_density_report *report_opt,
    int32_t n_cartoon_cps,
    const aim_cp *cartoon_cps_opt);

AIM_API aim_multipole_approx_density *aim_h5_load_approx_density(
    const char *h5_path,
    aim_multipole_approx_density_report *report_out_opt,
    int32_t *status_out);

AIM_API int32_t aim_h5_build_and_store_approx_density(
    aim_ctx *ctx,
    const char *h5_path,
    const aim_multipole_approx_density_options *options_opt);

/* Analytical Gaussian density-fitting storage (/basis/auxiliary_density & /approx_density/gaussian_df).
 * When h5_path has no "#mol_id" suffix and does not yet exist on disk, initializes a standalone
 * stripped-orbital single_molecule container (without /orbitals or /rdm) for DF-only use. */
AIM_API int32_t aim_h5_write_gaussian_df(
    const char *h5_path,
    const aim_gaussian_df *gdf);

AIM_API aim_gaussian_df *aim_h5_load_gaussian_df(
    const char *h5_path,
    int32_t *status_out);

/* Read /aim/eval_mode ("exact", "df_polish", "df_only") and /aim/research_grade (1 or 0) */
AIM_API int32_t aim_h5_read_eval_mode(
    const char *h5_path,
    int32_t *df_mode_out,
    int32_t *research_grade_out);

/* CONVENTIONS.md K3: a basin that contains more than one nucleus is a multi-nuclear basin; it is reported as such and
 * never divided. The nucleus that has no attractor of its own lies in the basin of another (aim_atom_result.host_basin).
 * This lists those basins from the stored basin table: the row of the basin, the nuclei it contains (0-based, the one
 * whose attractor it holds first, when it holds one), a name made of the element symbols and 1-based indices of the
 * nuclei joined by '+' (for example "O9+H3"), the sum of their charges, the population and the charge Z - N of the
 * basin. A nucleus that is on a zero-flux surface (host_basin < 0) belongs to no basin and is not listed here.
 * At most `capacity` entries are written; *n_out is the number of multi-nuclear basins in the file, which may exceed
 * the capacity (pass capacity 0 and out NULL to count). A file without such a basin gives 0. */
#define AIM_MULTINUCLEAR_MAX_NUCLEI 8
typedef struct aim_multinuclear_basin {
    int32_t basin_row;
    int32_t n_nuclei;                                /* all of them; at most AIM_MULTINUCLEAR_MAX_NUCLEI are listed */
    int32_t nuclei[AIM_MULTINUCLEAR_MAX_NUCLEI];
    char    name[96];
    double  nuclear_charge;
    double  N;
    double  q;
    /* The cusp test at the nuclei the basin holds, parallel to nuclei[] (0 .. min(n_nuclei, MAX) - 1). A nonrelativistic
     * wavefunction has the Kato cusp rho(r) ~ rho(0) (1 - 2 Z r) at a nucleus, so the density has a maximum there when
     * the rest of it slopes less steeply than the cusp, 2 Z rho > |grad rho|, and the Gaussian basis, which has no cusp,
     * lacks that maximum: the basin is multi-nuclear by an artifact of the basis. Where 2 Z rho <= |grad rho| an exact
     * density has no maximum either. rho, grad (the norm of the gradient) and two_z_rho are those of the stored
     * wavefunction at the nucleus, NAN where not evaluated; cusp[k] is 0 for the nucleus whose attractor the basin
     * holds, 1 when 2 Z rho > |grad rho| (an exact density would have a maximum at the nucleus), 2 when
     * 2 Z rho <= |grad rho|, and -1 when it was not evaluated (the stored state is not a nonrelativistic wavefunction
     * that can be loaded from the file). */
    double  rho[AIM_MULTINUCLEAR_MAX_NUCLEI];
    double  grad[AIM_MULTINUCLEAR_MAX_NUCLEI];
    double  two_z_rho[AIM_MULTINUCLEAR_MAX_NUCLEI];
    int32_t cusp[AIM_MULTINUCLEAR_MAX_NUCLEI];
} aim_multinuclear_basin;

AIM_API int32_t aim_h5_read_multinuclear_basins(
    const char *h5_path, int32_t capacity, aim_multinuclear_basin *out, int32_t *n_out);

/* The partition of the energy that the per-basin V_BIE / E_BIE of a project file are rows of. The energy of the molecule is
 * one number, and every partition below sums to it (up to the integration error); how it is assigned to the basins is not
 * one thing, so the rows of different partitions are not comparable, basin by basin, and a table must say which one it is.
 *
 *  "punctured_maxwell_ray"       The canonical BIE of CONVENTIONS.md Section 3: the energy of a basin is its kinetic energy G
 *                                plus the electrostatic field energy located in the basin, (8 pi)^-1 integral over the basin
 *                                of |E_tot|^2 minus the self fields of the nuclei, with the nucleus of the basin punctured
 *                                (and the exchange-correlation field energy). The energy follows the field in space, not the
 *                                charges. Integrated by the adaptive ray integrator, or by the lines of the natural flow
 *                                when the ray route cannot verify or refuses the topology of a state that it supports: the
 *                                name is that of the energy, and the rows of the two compare.
 *  "topological_component_sum"   The energy follows the charges, with the electron as the owner of what it feels: G plus the
 *                                attraction of the electrons of the basin to all the nuclei in full, one half of their
 *                                Hartree energy with all the electrons, their exchange-correlation energy, and one half of
 *                                the nuclear repulsion of each nucleus in the basin (with every other nucleus). Integrated
 *                                on the natural-flow basins (Biegler-Koenig) of the topological integrator: the default of
 *                                a molecule of more than two atoms, with a non-nuclear attractor or a multi-nuclear basin,
 *                                of a density cutoff, of a DF-only density, and of the four-component states.
 *  "punctured_maxwell_field"     A bounded four-component all-space field reference for one real nucleus and one verified
 *                                isolated J0 attractor. It integrates the signed rest-subtracted Dirac kinetic channel and
 *                                operator-matched Coulomb/Gaunt/Breit field channels with compactified radial and adaptive
 *                                positive-Lebedev quadrature. It does not use the ray integrator and does not cover a
 *                                multi-basin four-component project.
 * Written by the project run (aim_h5_run_project, aim refine) as the attribute "partition" of the groups /aim/basins and
 * /aim/bie, and carried by the WFX <AIM Results Summary> (bie_partition) and the JSON preview. A project without energies
 * has none. */
#define AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY    "punctured_maxwell_ray"
#define AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM "topological_component_sum"
#define AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD "punctured_maxwell_field"

/* Sets the partition of a project file, or removes it when partition is NULL or empty (a file with no energies). Any other
 * name than the three above is AIM_ERR_ARG. AIM_ERR_PARSE when the file has no basin table to label. */
AIM_API int32_t aim_h5_write_bie_partition(const char *h5_path, const char *partition);

/* Reads it into out (capacity at least 32). AIM_OK, with *inferred_out 0, when the file records it. A file written before
 * the partition was recorded, which has energies, gets the one that its datasets imply and *inferred_out 1: component
 * datasets identify topological_component_sum, a named punctured_maxwell_field group identifies that field route, and a
 * table of e_intra alone identifies punctured_maxwell_ray. AIM_ERR_UNSUPPORTED, with out empty, when the file has no
 * energies. inferred_out may be NULL. */
AIM_API int32_t aim_h5_read_bie_partition(
    const char *h5_path, char *out, size_t capacity, int32_t *inferred_out);

/* Route outcome for BIE in /aim/bie_status and /aim/bie_reason. status is one of
 * "available", "unavailable", "unsupported", "convergence_unresolved" or "not_requested". A file written before this
 * record existed returns "available" with inferred=1 when its stored basin/BIE data contain energies. Old files without
 * a BIE record return AIM_ERR_UNSUPPORTED; this leaves the separate pair-density reason query unchanged. */
typedef struct aim_h5_bie_status_record {
    char status[32];
    char reason[128];
    int32_t recorded;
    int32_t inferred;
} aim_h5_bie_status_record;
AIM_API int32_t aim_h5_read_bie_status(const char *h5_path, aim_h5_bie_status_record *out);

/* A density with no isolated attractor has no basin: CONVENTIONS.md K3 asks a basin to contain exactly one attractor, and
 * a continuum of maxima, as the spherical shell around a cage at the nucleus of a one-electron ion in a p-only basis, is
 * none. aim_h5_run_project_selected then returns AIM_ERR_UNSUPPORTED after writing the critical-point graph, with
 * /aim/status "refused", /aim/refusal_code (here "no_isolated_attractor"), /aim/refusal_reason (a sentence naming the
 * cause, for the shell "degenerate maximum manifold") and /aim/refusal_degenerate_points (the number of degenerate zeros
 * of the gradient that the search reached). No basin table is written: an empty one with a generic status would read as
 * a molecule of N = 0.
 * This reads them. AIM_OK when the project was refused, AIM_ERR_UNSUPPORTED when it was not (any other status),
 * AIM_ERR_RANGE when a buffer is too small. Either text buffer may be NULL with capacity 0; n_degenerate_out may be
 * NULL. */
AIM_API int32_t aim_h5_read_project_refusal(
    const char *h5_path,
    char *code_out, size_t code_capacity,
    char *reason_out, size_t reason_capacity,
    int32_t *n_degenerate_out);

/* Read effective /aim/density_cutoff, /aim/population_tolerance, /aim/scale_factor, and override flags
 * (any output pointer may be NULL; at least one output pointer must be non-NULL). */
AIM_API int32_t aim_h5_read_project_tolerances(
    const char *h5_path,
    double *density_cutoff_out_opt,
    double *population_tolerance_out_opt,
    double *scale_factor_out_opt,
    int32_t *cutoff_override_out_opt,
    int32_t *pop_tol_override_out_opt);

AIM_API int32_t aim_h5_write_persistence_tree(
    const char *h5_path,
    int32_t n_peaks,
    const aim_persistence_peak *peaks,
    const aim_persistence_report *report_opt);

AIM_API int32_t aim_h5_read_persistence_tree(
    const char *h5_path,
    int32_t *n_peaks_out,
    int32_t capacity,
    aim_persistence_peak *peaks_out,
    aim_persistence_report *report_out_opt);

/* /aim/debug traced gradient paths (BCP bond-path branches, RCP branches, & basin-flow debug rays) */
enum aim_h5_path_kind {
    AIM_H5_PATH_BOND_BRANCH    = 1, /* ascending grad(rho) branch from a (3,-1) BCP to a (3,-3) attractor */
    AIM_H5_PATH_RING_BRANCH    = 2, /* branch from a (3,+1) RCP */
    AIM_H5_PATH_BASIN_FLOW_RAY = 3, /* sampled basin-integration / steepest-ascent diagnostic ray */
    AIM_H5_PATH_CUSTOM_DEBUG   = 4  /* general solver/user diagnostic trajectory */
};

typedef struct aim_h5_traced_path_meta {
    int32_t path_kind;           /* enum aim_h5_path_kind */
    int32_t source_cp_index;     /* 0-based CP index (e.g. BCP index), or -1 */
    int32_t branch_sign;         /* -1 or +1 along principal eigenvector, or 0 */
    int32_t terminus_atom_index; /* 0-based nucleus/atom index reached, or -1 */
    int32_t terminus_cp_index;   /* 0-based attractor CP index reached, or -1 */
    int32_t n_points;            /* number of 3D vertices in this path */
    int32_t point_offset;        /* 0-based start offset into points_xyz[total_points * 3] */
    int32_t converged;           /* 1 if reached a listed attractor/terminus, else 0 */
    double  arc_length_bohr;     /* cumulative Euclidean polyline arc length in bohr */
    double  min_rho;             /* minimum density sampled along path */
    double  max_rho;             /* maximum density sampled along path */
} aim_h5_traced_path_meta;

AIM_API int32_t aim_h5_write_traced_paths(
    const char *h5_path,
    int32_t n_paths,
    const aim_h5_traced_path_meta *paths,
    int32_t total_points,
    const double *points_xyz,
    const double *points_rho_opt,
    const double *points_grad_norm_opt);

/* Pass paths_out == NULL to query *n_paths_out and *total_points_out. */
AIM_API int32_t aim_h5_read_traced_paths(
    const char *h5_path,
    int32_t *n_paths_out,
    int32_t *total_points_out,
    int32_t max_paths,
    aim_h5_traced_path_meta *paths_out,
    size_t max_points,
    double *points_xyz_out,
    double *points_rho_out_opt,
    double *points_grad_norm_out_opt);

/* -------------------------------------------------------------------------
 * 8c. Solid-State Open-Standard HDF5 Bridge (ESHDF, QEH5, TREXIO) & T^3 Field
 * ------------------------------------------------------------------------- */
enum aim_h5_schema {
    AIM_H5_SCHEMA_UNKNOWN = 0,
    AIM_H5_SCHEMA_AIMH5   = 1,
    AIM_H5_SCHEMA_ESHDF   = 2,
    AIM_H5_SCHEMA_QEH5    = 3,
    AIM_H5_SCHEMA_TREXIO  = 4
};

AIM_API int32_t aim_h5_detect_schema(const char *path, int32_t *schema_out);
AIM_API int32_t aim_h5_import_eshdf(
    aim_ctx *ctx, const char *eshdf_path, const char *aimh5_out_path);
AIM_API int32_t aim_h5_export_eshdf(
    aim_ctx *ctx, const char *aimh5_path, const char *eshdf_out_path, const int32_t mesh_opt3[3]);
AIM_API int32_t aim_h5_import_qeh5(
    aim_ctx *ctx, const char *qe_path_or_savedir, const char *aimh5_out_path);
AIM_API int32_t aim_h5_export_qeh5(
    aim_ctx *ctx, const char *aimh5_path, const char *qe_out_path, const int32_t mesh_opt3[3]);
AIM_API int32_t aim_h5_import_trexio(
    aim_ctx *ctx, const char *trexio_path, const char *aimh5_out_path);
AIM_API int32_t aim_h5_export_trexio(
    aim_ctx *ctx, const char *aimh5_path, const char *trexio_out_path);
AIM_API int32_t aim_h5_periodic_grid_info(
    const char *aimh5_path, int32_t mesh_out3[3], double lattice_bohr_out9[9]);
/* Read the stored electron count of the selected periodic system. The flag
 * is one for a producer-reported count and zero for a Fourier-derived count
 * or an older file without count provenance. Both outputs are required. */
AIM_API int32_t aim_h5_read_periodic_electron_count(
    const char *aimh5_path, double *nelec_out, int32_t *source_reported_out);
/* Evaluate the C2 periodic cubic B-spline with the density-grid samples as
 * control coefficients. This approximation preserves the cell integral and
 * positivity of nonnegative samples but smooths values at individual knots. */
AIM_API int32_t aim_h5_eval_periodic_density(
    const char *aimh5_path, aim_int n_pts, const double *xyz_bohr,
    int32_t deriv_order, double *rho_out, double *grad_out, double *hess_out);

/* Route status of a density-grid run (/aim/route). In aim 0.0.2 both density-grid routes, the periodic cell
 * (/periodic/rho_grid, "periodic_scalar") and the isolated box (/fields/uniform_grid, "uniform_grid_scalar"), are
 * EXPERIMENTAL, and every run says so with the named reasons in the file, in the CLI summary and in the JSON:
 *   B18 (periodic only): the run returns AIM_ERR_CONVERGE for every input. The critical-point search is a sampled multistart
 *       and is never declared exhaustive in this release (nothing certifies its completeness; chi = 0 is necessary, not
 *       sufficient). unmet lists the criteria of this run that were not met, each with its value and its limit.
 *   B19 (both routes): the evaluator takes the samples as B-spline coefficients and so low-pass filters the density at grid
 *       scale, and a nuclear cusp is not representable on a uniform grid. Densities, gradients and Laplacians near the nuclei
 *       are unreliable and the populations of the route are not qualified. nuclear_* is what was measured: the evaluator
 *       minus the stored sample at the eight grid nodes around each nucleus, relative to the sample (NAN, with
 *       nuclear_evaluated = 0, when it was not evaluated). Not evaluated, and said so in summary: the cusp and core
 *       aliasing of an all-electron density, and the interpolation error between nodes.
 * grid_minus_count is the integral of the stored samples minus the electron count that the producer reported (NAN when
 * it reported none, or for the box). AIM_ERR_UNSUPPORTED when the file has no /aim/route (no run of a grid route, a run
 * before 0.0.2, or a build without HDF5). summary is the line the CLI prints; the file carries the same text; a text
 * that would not fit ends in " ... (truncated)" and is never cut silently. */
typedef struct aim_h5_grid_route {
    int32_t present;
    int32_t b18;                    /* the route cannot return AIM_OK (periodic) */
    int32_t b19;                    /* the nuclear-region density of the spline is unreliable (both) */
    int32_t nuclear_evaluated;
    int32_t nuclear_atom;           /* 0-based nucleus with the largest relative mismatch, or -1 */
    double  nuclear_relative_max;   /* max over nuclei and the 8 nodes of |evaluator - sample| / |sample| */
    double  nuclear_absolute_max;   /* max over nuclei and the 8 nodes of |evaluator - sample| (electrons/bohr^3) */
    double  grid_minus_count;
    char    route[32];              /* "periodic_scalar" | "uniform_grid_scalar" */
    char    status[16];             /* "experimental" */
    char    release[16];            /* "0.0.2" */
    char    blockers[32];           /* "B18,B19" | "B19" */
    char    unmet[1536];            /* B18: the unmet criteria of this run, named with values; empty for the box */
    char    summary[4096];
} aim_h5_grid_route;
AIM_API int32_t aim_h5_read_grid_route(const char *h5_path, aim_h5_grid_route *out);

/* Periodic T^3 crystal zero-flux IAS integration strategy (crystal.ias_mode / --crystal-ias). */
enum aim_crystal_ias_mode {
    AIM_CRYSTAL_IAS_VORONOI_POLISH = 0, /* lock crystallographic mirror faces; polish curved faces */
    AIM_CRYSTAL_IAS_VORONOI_ONLY   = 1, /* fast analytical Wigner-Seitz / radical-Voronoi polyhedra */
    AIM_CRYSTAL_IAS_OWNER_GRID     = 2  /* adaptive 2x2x2 Gauss subcell 3D periodic gradient-ascent owner grid */
};

/* Write or replace /fields/uniform_grid on an isolated aim_h5 molecule container:
 *   mesh3[3] >= 4, origin_bohr3[3], row-major step vectors axes_bohr9[9] with det(axes) != 0,
 *   and C-order scalar field rho_grid[mesh[0] * mesh[1] * mesh[2]].
 * Creates a standalone single_molecule container when aimh5_path has no "#mol_id" and does not exist. */
AIM_API int32_t aim_h5_write_uniform_grid(
    const char *aimh5_path,
    const int32_t mesh3[3],
    const double origin_bohr3[3],
    const double axes_bohr9[9],
    const double *rho_grid,
    double nelec_opt,
    int32_t nelec_source_reported);

AIM_API int32_t aim_h5_uniform_grid_info(
    const char *aimh5_path,
    int32_t mesh_out3[3],
    double origin_bohr_out3[3],
    double axes_bohr_out9[9]);

/* Evaluate the Neumann-reflected C2 cubic B-spline over isolated /fields/uniform_grid;
 * returns zero density and derivatives outside the bounding parallelepiped. */
AIM_API int32_t aim_h5_eval_uniform_grid_density(
    const char *aimh5_path,
    aim_int n_pts,
    const double *xyz_bohr,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out);

/* -------------------------------------------------------------------------
 * 8d. Molecular Graph, Subset Refine, Cartesian NO/Field Grids, 3-Way Codec & Seed Driver
 * ------------------------------------------------------------------------- */
typedef struct aim_h5_project_options {
    int32_t        compute_bie;          /* enum aim_h5_bie_mode */
    int32_t        populate_integrals;   /* 0=none, 1=1e, 2=1e+2e */
    int32_t        graph_only;           /* 1 = stop after topology, traced paths & /aim/molecular_graph */
    int32_t        force_c1_symmetry;    /* 1 = explicit C1 evaluation */
    int32_t        n_selected_basins;    /* 0 = all atoms; >0 = 1-based subset in selected_basins[] */
    const int32_t *selected_basins;      /* nullable [n_selected_basins], 1-based atom indices */
    double         scale_factor;         /* <= 0 selects 1.0; >1.0 finer, <1.0 coarser */
    int32_t        store_cartesian_ias;  /* 1 = persist angular + Cartesian IAS surface rays in /aim/ias */
    double         density_cutoff;       /* <= 0 selects mode default (1e-12 exact/polish, 1e-4 df_only) */
    double         population_tolerance; /* <= 0 selects mode default (1e-4 exact/polish, 5e-3 df_only; 2e-3 4c >=50e) */
} aim_h5_project_options;

AIM_API int32_t aim_h5_write_molecular_graph(
    const char *h5_path,
    int32_t n_cps,
    const aim_cp *cps,
    int32_t n_bonds,
    const int32_t *bond_pairs2,
    const int32_t *bcp_indices_opt);

AIM_API int32_t aim_h5_read_molecular_graph(
    const char *h5_path,
    int32_t *n_cps_out,
    int32_t *n_bonds_out,
    int32_t max_bonds,
    int32_t *bond_pairs2_out,
    int32_t *bcp_indices_out_opt);

/* Graph-only molecular runs leave n_atoms_out at zero. A requested IAS export
 * stores converged patches and their angular and Cartesian coordinates. Missing
 * patches are counted in /aim/ias/n_unconverged and return AIM_ERR_CONVERGE.
 * Periodic-grid input supports a full density-only project with default options. */
AIM_API int32_t aim_h5_run_project_ext(
    aim_ctx *ctx,
    const char *h5_path,
    const aim_h5_project_options *options_opt,
    int32_t *n_cps_out,
    int32_t *n_atoms_out);

/* The selector report describes the scalar field actually used by an end-to-end
 * project run. requested_id is "auto" when requested_selector_opt is NULL or
 * empty. effective_id is the registry field that defines the partition; a
 * monotone descriptor, when explicitly requested, is recorded separately and
 * does not replace raw-density basin populations. Marks use AIM_MARK_* and
 * tiers use AIM_TIER_* from aim/wfn.h. A zero n_selected_basins means all
 * basins; explicit 1-based basin IDs remain in /aim/selector in the file. */
enum {
    AIM_H5_SELECTOR_ID_CAP = 32,
    AIM_H5_SELECTOR_TRANSFORM_CAP = 32,
    AIM_H5_SELECTOR_FRAME_CAP = 32,
    AIM_H5_SELECTOR_REPRESENTATION_CAP = 32
};

typedef struct aim_h5_selector_report {
    char requested_id[AIM_H5_SELECTOR_ID_CAP];
    char effective_id[AIM_H5_SELECTOR_ID_CAP];
    char descriptor_id[AIM_H5_SELECTOR_ID_CAP];
    char transform_id[AIM_H5_SELECTOR_TRANSFORM_CAP];
    char slice_frame[AIM_H5_SELECTOR_FRAME_CAP];
    char representation_id[AIM_H5_SELECTOR_REPRESENTATION_CAP];
    int32_t registry_marks[5]; /* M1..M5: AIM_MARK_* */
    int32_t marks_met;
    int32_t tier;              /* AIM_TIER_* */
    int32_t best_case_tier;    /* AIM_TIER_* */
    int32_t rho_alias_to_J0_space;
    int32_t n_selected_basins; /* 0 means all basins */
    int32_t populate_integrals; /* resolved value actually requested from the core */
} aim_h5_selector_report;

/* Select a registry-backed field while running the same project pipeline as
 * aim_h5_run_project_ext. NULL/empty selection chooses rho for scalar, Pauli
 * and periodic representations, and J0_space on the nuclear-rest slice for a
 * Dirac four-component spinor. "f_of_rho" is an explicit ln(1+rho) descriptor
 * of the same raw-rho partition. Existing "rho" requests remain an alias for
 * J0_space on four-component input. Diagnostic/red registry entries cannot
 * define basins. A populate_integrals value of -1 requests representation-
 * dependent automatic selection on this API; older entry points retain their
 * original option range. */
AIM_API int32_t aim_h5_run_project_selected(
    aim_ctx *ctx,
    const char *h5_path,
    const aim_h5_project_options *options_opt,
    const char *requested_selector_opt,
    aim_h5_selector_report *selector_report_opt,
    int32_t *n_cps_out,
    int32_t *n_atoms_out);

/* Generate/update the Cartesian IAS samples from the already stored molecular
 * graph. This does not rerun topology, basin populations or project status. */
AIM_API int32_t aim_h5_generate_cartesian_ias(aim_ctx *ctx, const char *h5_path);

AIM_API int32_t aim_h5_generate_grid(
    aim_ctx *ctx,
    const char *h5_path,
    const char *grid_name,
    const char *field_name,
    double spacing_bohr,
    const char *cube_out_path_opt);

/* aim.container.v1 exports include a human-readable preview of available
 * geometry, scalar orbitals, topology and basin observables. source_hex,
 * source_size and source_format carry the authoritative native file, preserving
 * spinors, additional molecules and analysis groups on same-format restoration.
 * Without all three file-image members, a structured document describes a scalar
 * primitive orbital model (optional imaginary coefficients in mo_prim_coeffs_im) with optional topology and basin data. */
AIM_API int32_t aim_json_export_file(const char *src_path, const char *json_out_path);
AIM_API int32_t aim_json_import_to_h5(const char *json_path, const char *h5_out_path);
AIM_API int32_t aim_convert_container(const char *src_path, const char *dst_path);

typedef struct aim_qc_driver_info {
    char    slug[32];
    char    executable[256];
    int32_t available;
    int32_t supports_pbc;
    int32_t supports_4c;
} aim_qc_driver_info;

AIM_API int32_t aim_qc_discover_drivers(
    int32_t capacity, aim_qc_driver_info *out, int32_t *n_found_out);

AIM_API int32_t aim_qc_compute_from_seed_wfx(
    aim_ctx *ctx,
    const char *seed_wfx_path,
    const char *driver_opt,
    const char *out_path,
    int32_t compute_bie,
    int32_t run_aim);

/* Opt-in diagnostics persisted below /aim/diagnostics. A request replaces the
 * complete diagnostics group atomically; passing components == 0 clears any
 * previous result. An empty explicit basin list uses /aim/selector's stored
 * effective 1-based subset when present, or all stored basins otherwise.
 * surface is an optional caller-owned mesh for noether_current. IAS current
 * flux uses stored/generated Cartesian IAS patches when surface is NULL and
 * the IAS component is requested. stored_boundary_motion applies only to
 * those stored patches. A moving request is retained as unavailable for the
 * relative-flux component because these stored patches carry no velocity data;
 * the laboratory-frame flux is still reported. */
enum aim_h5_diagnostic_component {
    AIM_H5_DIAG_NOETHER_CURRENT = 1u << 0,
    AIM_H5_DIAG_EHRENFEST_FORCE = 1u << 1,
    AIM_H5_DIAG_IAS_CURRENT_FLUX = 1u << 2
};

typedef struct aim_h5_diagnostics_options {
    uint32_t components;
    int32_t n_selected_basins;
    const int32_t *selected_basins; /* optional [n_selected_basins], 1-based */
    const aim_diagnostic_surface *surface; /* optional caller-supplied Noether-current mesh */
    const aim_diagnostic_current_options *current_options;
    int32_t stored_boundary_motion; /* enum aim_diagnostic_boundary_motion */
} aim_h5_diagnostics_options;

AIM_API int32_t aim_h5_run_project_diagnostics(
    aim_ctx *ctx,
    const char *h5_path,
    const aim_h5_diagnostics_options *options_opt);

#ifdef __cplusplus
}
#endif

#endif /* AIM_H5_H */

/* include/aim/observables.h */
/*
 * aim/observables.h — Complete Pointwise Field Observatory, Exact AOM Localization /
 *                     Delocalization (lambda / delta), & Energy-Tied Ring Aromaticity
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_OBSERVABLES_H
#define AIM_OBSERVABLES_H


#ifdef __cplusplus
extern "C" {
#endif

/* Complete pointwise real-space AIM observable suite at one coordinate r_bohr:
 * covers Bader (1990), TOPOND, critic2, Multiwfn, and canonical AIM fields.
 * Scalar EDF cores lack orbital currents and kinetic stresses; these entries are NaN. */
typedef struct aim_point_observables {
    double rho;             /* electron density rho(r) (with <EDF>) */
    double grad_norm;       /* |grad rho(r)| */
    double grad[3];         /* Cartesian grad rho(r) */
    double hess[9];         /* symmetric row-major Hessian d_a d_b rho(r) */
    double hess_eig[3];     /* ascending Hessian eigenvalues lambda_1 <= lambda_2 <= lambda_3 */
    double laplacian;       /* del^2 rho(r) = lambda_1 + lambda_2 + lambda_3 */
    double L_topond;        /* -del^2 rho(r) (Gatti TOPOND convention; positive in VSCCs) */
    double ellipticity;     /* lambda_1 / lambda_2 - 1 when lambda_2 < 0, else NaN */
    double bond_metallicity;/* rho / del^2 rho when |del^2 rho| > 0, else NaN */

    double G;               /* positive-definite kinetic energy density >= 0 */
    double K;               /* Schrodinger Laplacian kinetic energy density */
    double L_bader;         /* K - G = -0.25 * del^2 rho */
    double G_parallel;      /* component of G along unit grad rho */
    double G_perp;          /* G - G_parallel */
    double j_paramag[3];    /* paramagnetic orbital probability current (0 for real orbitals) */
    double G_weizsacker;    /* |grad rho|^2 / (8 rho) */
    double D_pauli;         /* intrinsic Pauli density G - G_weizsacker - |j_paramag|^2/(2 rho) */
    double G_tf;            /* uniform-gas Thomas-Fermi kinetic density (3/10)(3 pi^2)^(2/3) rho^(5/3) */

    double stress[9];       /* Bader symmetric 3x3 quantum stress tensor sigma_{ab}(r) */
    double stress_trace;    /* Tr(sigma) = -G - K = 0.25 del^2 rho - 2G */
    double F_ehrenfest[3];  /* Ehrenfest force density F_a = -sum_b d_b sigma_{ab} */

    double elf;             /* Becke-Edgecombe Electron Localization Function in [0, 1] */
    double lol;             /* Schmider-Becke Localized Orbital Locator in [0, 1] */
    double rdg;             /* Reduced Density Gradient s = |grad rho| / (2 (3 pi^2)^(1/3) rho^(4/3)) */
    double nci;             /* sign(lambda_2) * rho (Johnson-Yang non-covalent interaction descriptor) */
    double dori;            /* Density Overlap Regions Indicator in [0, 1] */
    double shannon_entropy; /* -rho ln rho */
    double fisher_info;     /* |grad rho|^2 / rho */
    double esp;             /* electrostatic potential phi_tot(r) in hartree / |e| */
    double v_virial;        /* local virial potential energy density Tr(sigma) = -2G + 0.25 del^2 rho */
    double H_cremer_kraka;  /* total energy density H = G + v_virial = 0.25 del^2 rho - G */
} aim_point_observables;

AIM_API int32_t aim_eval_observables_batch(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t include_esp,
    aim_point_observables *out);

/* Status of every AOM-derived output.
 *
 * What is built from the atomic overlap matrices (the AOM and its populations, lambda(A), delta(A,B), the AOM quadrupoles,
 * V_xc(A,B), the ring indices, the four-component lambda and delta, the basin-resolved terms of the NMR couplings that are
 * traced with the AOM, and the AOM weights of the GASSCF active-space plan) is an approximation: the quadrature of an integrand
 * that is discontinuous at the zero-flux surfaces has no error estimate. Every such output is labelled with this string: in the
 * summary lines of the command line, in the
 * JSON ("approximation", one field per quantity group), and as the attribute "status" of the datasets of the .aimh5
 * (aim_h5_read_aom_status lists them). Nothing is changed numerically.
 *
 * Measured scatter (native RHF, default settings), the only bound there is until there is an estimate:
 *   - between the quadrature tolerance settings 1e-3, 1e-4 and 1e-5 of the same run (water, methane) a population changes by
 *     up to 1.5e-2 (1.3e-2 on the symmetric grids), lambda(A) by up to 1.3e-2 and delta(A,B) by up to 1.7e-3;
 *   - against --symmetry off, which tunes its own grid, the populations differ by 5.4e-4 (water), 1.5e-3 (ammonia) and
 *     5.8e-3 (methane), lambda(A) by 5.8e-4, 1.6e-3 and 4.7e-3, and delta(A,B) by 3.6e-5 to 5.6e-4;
 *   - on the same grid, with and without the symmetry reduction of the AOM, they agree to 1e-13. */
#define AIM_AOM_STATUS "approximate: no error estimate in " AIM_VERSION_STRING
AIM_API const char *aim_aom_status(void);

/* Per-basin Atomic Overlap Matrix (AOM) & Fermion Localization / Delocalization summary. All of it carries AIM_AOM_STATUS.
 *
 * Which states: a determinant (RHF, ROHF, UHF: the exchange of the occupied orbitals), and a correlated state with an exact 2-RDM
 * (pair-density tier AIM_XC_EXACT_2RDM: the GASSCF and FCI states of aim). For the second, lambda(A), delta(A,B) and V_xc(A,B) are
 * the integrals of the exact exchange-correlation cumulant of the pair density over the basins, so that
 * lambda(A) + (1/2) sum_{B != A} delta(A,B) = N(A) holds with the correlated pair density, up to the quadrature of the AOM, and the
 * modes of the cumulant must be expressed in the natural orbitals of the state (else AIM_ERR_UNSUPPORTED) and the pair density must
 * integrate to the electron number (else AIM_ERR_PRECISION), with the reason in aim_last_error_detail(). A state whose pair density
 * is a Kohn-Sham model or a low-rank fit with a residual is refused (AIM_ERR_UNSUPPORTED). */
typedef struct aim_aom_atom_result {
    int32_t atom_index;
    double  N;                     /* basin population N(Omega_A) from AOM trace */
    double  lambda_loc;            /* Fermi-hole localization index lambda(A) */
    double  deloc_total;           /* sum_{B != A} delta(A, B) */
    double  percent_loc;           /* l(Omega_A) = lambda(A) / N(Omega_A) */
    double  variance;              /* N(Omega_A) - lambda(A) = 0.5 * deloc_total */
    double  sum_rule_residual;     /* N(Omega_A) - (lambda(A) + 0.5 * deloc_total) */
    double  quadrupole_traceless[9]; /* -int_{Omega_A} (3 d_a d_b - r^2 delta_{ab}) rho dV */
    double  r_bonded;              /* shortest nuclear distance to a resolved BCP connected to A, NaN if none */
    double  r_nonbonded;           /* effective spherical 0.001 a.u. radius (3*V/(4*pi))^(1/3) */
} aim_aom_atom_result;

AIM_API int32_t aim_compute_aom_localization(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_atoms,
    const aim_atom_result *atoms_opt,  /* nullable per-atom isodensity volumes in atom order */
    aim_aom_atom_result *aom_out,      /* [n_atoms] */
    double *aom_re_out,                /* nullable [n_atoms * n_no * n_no] */
    double *delta_out,                 /* nullable [n_atoms * n_atoms] */
    double *vxc_pair_out);             /* nullable [n_atoms * n_atoms] symmetric V_xc(A,B) in hartree */

#define AIM_DEFAULT_MAX_RING_MEMBERS 12
#define AIM_MAX_RING_MEMBERS 256

/* Fundamental topological ring & AIM energy-tied atomic aromaticity partition. For a determinant I_ring and MCI are the determinant
 * formulas; for a correlated state (an exact 2-RDM) they are the natural-orbital form, in which each natural orbital enters each
 * spin channel with the weight n_i / 2 (the determinant formula for occupations 0 and 2; the higher cumulants are neglected, an
 * approximation like the rest of the AOM quantities). PDI, E_xc_12_sum, E_xc_trans_sum and the bond equalization of E_arom_total
 * are from the exact pair density. */
typedef struct aim_ring_aromaticity {
    int32_t  n_members;
    int32_t  member_cap;
    int32_t *member_atoms;
    int32_t  rcp_index;
    double   ring_center[3];
    double   I_ring;                               /* Giambiagi-Bultinck multicenter index */
    double   I_ring_norm;                          /* |I_ring|^(1 / n_members) */
    double   MCI;                                  /* multicenter delocalization index (NaN for n_members > 20) */
    double   PDI;                                  /* para-delocalization index (n_members == 6; else NaN) */
    double   E_xc_12_sum;                          /* summed 1,2-bonded ring XC energy in hartree */
    double   E_xc_trans_sum;                       /* summed >=1,3 trans-annular XC stabilization in hartree */
    double   E_arom_total;                         /* signed trans-annular exchange weighted by local bond equalization */
    double  *per_atom_E_xc_12;
    double  *per_atom_E_xc_trans;
    double  *per_atom_eta_eq;
    double  *per_atom_E_arom;                      /* local contribution to the exchange-based estimator (hartree) */
    double  *per_atom_weight;                      /* fraction of E_arom_total carried by atom A */
} aim_ring_aromaticity;

AIM_API void aim_ring_aromaticity_free(int32_t n_rings, aim_ring_aromaticity *rings);

AIM_API int32_t aim_compute_aromaticity(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t max_rings,
    aim_ring_aromaticity *rings_out,
    int32_t *n_rings_out); /* required capacity; positive insufficient max_rings returns AIM_ERR_RANGE */

/* Persist /aim/localization and /aim/aromaticity datasets into aim_h5 container. */
AIM_API int32_t aim_h5_write_localization_and_aromaticity(
    const char *h5_path,
    int32_t n_atoms,
    int32_t n_orb,
    const aim_aom_atom_result *aom_atoms,
    const double *aom_re_opt,
    const double *delta_mat_opt,
    const double *vxc_mat_opt,
    int32_t n_rings,
    const aim_ring_aromaticity *rings_opt);

/* AIM-Guided GASSCF / CASSCF Active-Space Selector via Real-Space Basin Overlap S_ij(Omega_A) */
enum aim_gasscf_space_kind {
    AIM_GAS_INACTIVE_CORE  = 0,
    AIM_GAS1_ACTIVE_OCC    = 1,
    AIM_GAS2_ACTIVE_CORR   = 2,
    AIM_GAS_SECONDARY_VIRT = 3
};

typedef struct aim_gasscf_orbital_entry {
    int32_t mo_index;              /* 0-based orbital/NO index (including orthogonal virtuals when n_no < nao) */
    double  occupation;            /* orbital occupation in [0, 2] */
    double  target_basin_weight;   /* fraction of integrated S_ii belonging to the selected basins */
    double  boundary_entanglement; /* 4 * w_i * (1 - w_i) peak across active-basin boundary */
    int32_t gas_space;             /* enum aim_gasscf_space_kind */
} aim_gasscf_orbital_entry;

typedef struct aim_gasscf_plan {
    int32_t n_orb;
    int32_t n_selected_basins;
    int32_t n_inactive_orb;
    int32_t n_gas1_orb;
    int32_t n_gas2_orb;
    int32_t n_active_orb;
    int32_t n_active_elec;
    double  target_electron_sum;
    double  inter_region_deloc;
    char    deck_snippet[2048];
} aim_gasscf_plan;

AIM_API int32_t aim_select_gasscf_active_space(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_selected_basins,
    const int32_t *selected_basins_1based,
    int32_t max_active_orb,
    const char *host_slug_opt,
    aim_gasscf_plan *plan_out,
    int32_t orb_cap,
    aim_gasscf_orbital_entry *orbs_out);

/* Spin-pure Generalized Active Space SCF (GASSCF / CASSCF / RASSCF) Solver */
#define AIM_GASSCF_MAX_SPACES 6
#define AIM_GASSCF_MAX_ACT_ORBITALS 12

typedef struct aim_gasscf_spec {
    int32_t multiplicity;                    /* 2S + 1 (>= 1; <= 0 preserves seed multiplicity) */
    int32_t n_inactive;                      /* < 0 auto-selects inactive/active partition */
    int32_t n_gas;                           /* 0 = auto (CAS/RAS/GAS); 1..AIM_GASSCF_MAX_SPACES */
    int32_t gas_norb[AIM_GASSCF_MAX_SPACES]; /* active MOs in each GAS shell */
    int32_t cum_min[AIM_GASSCF_MAX_SPACES];  /* cumulative minimum electrons in GAS 0..g */
    int32_t cum_max[AIM_GASSCF_MAX_SPACES];  /* cumulative maximum electrons in GAS 0..g */
    int32_t max_iterations;                  /* <= 0 selects 200 macroiterations */
    double  grad_tol;                        /* <= 0 selects 1e-5 Ha: the largest element of the orbital gradient */
    int32_t accept_unconverged;              /* 0: a solve whose orbital gradient is still above grad_tol after max_iterations returns
                                              * NULL; nonzero: return the last wavefunction, with converged = 0 and AIM_ERR_CONVERGE */
} aim_gasscf_spec;

typedef struct aim_gasscf_solve_report {
    int32_t converged;
    int32_t iterations;
    int32_t nao;
    int32_t n_mo;
    int32_t n_inactive;
    int32_t n_active_orb;
    int32_t n_active_elec;
    int32_t n_gas;
    int32_t n_det;
    int32_t two_spin_S;
    double  seed_energy_ha;
    double  total_energy_ha;
    double  correlation_energy_ha;
    double  s2_expectation;                  /* exact S(S+1) on spin-pure GASSCF state */
    double  spin_contamination;              /* |s2_expectation - S*(S+1)| (< 1e-10) */
    double  orbital_grad_max;                /* of the orbitals that are returned (the last step's, not the one before) */
    int32_t status;                          /* AIM_OK; AIM_ERR_CONVERGE: not converged (the numbers above are those of the last step);
                                              * another code: nothing was solved */
    char    detail[200];                     /* status explanation, or a note that an optional report diagnostic was unavailable */
    /* What the point group did to the optimization. A symmetry-adapted GASSCF (--symmetry auto, the default) is a CONSTRAINED optimization:
     * the orbitals carry the irreps of the point group under which the orbital spaces are closed and the step keeps them, so the
     * result is the best symmetric solution. Where the C1 optimum breaks the symmetry it can be lower (the default space of CH3 by
     * 2.5 mEh, the triplet O2 CAS(6,6) by 23 mEh); --symmetry off is the unconstrained optimum. */
    int32_t sym_constrained;                 /* 1: constrained to a point group; 0: a C1 optimization */
    char    sym_group[16];                   /* the group of the integrals ("C1": none) */
    char    sym_subgroup[16];                /* the Abelian subgroup whose irreps label the orbitals ("": they are not labelled) */
    int32_t sym_ops_projected;               /* operations that the orbital step was projected on beyond the labels (0: none) */
    int32_t sym_ci_dim;                      /* determinants in the solved sector (n_det when not reduced) */
    char    sym_constraint[256];             /* the same in words, e.g. "constrained to D3h (full group projection of the orbital step on 12
                                              * operations; ...)" or "unconstrained: --symmetry off, a C1 optimization" */
} aim_gasscf_solve_report;

/* aim_wfn_run_gasscf and aim_wfn_gasscf_from_geometry return NULL when the scalar solve did not converge (unless the specification
 * accepts the last step) or when it could not be set up; the report says which. The state-averaged joint solver is the separate
 * experimental-preview API aim_wfn_run_gasscf_ensemble. */
AIM_API aim_wfn *aim_wfn_run_gasscf(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    const aim_gasscf_spec *spec_opt,
    aim_gasscf_solve_report *report_out);

AIM_API aim_wfn *aim_wfn_gasscf_from_geometry(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const aim_gasscf_spec *spec_opt,
    aim_gasscf_solve_report *report_out);

/* State-Interaction Transition Density Partition <Psi_0 | Op | Psi_1> over Real-Space Basins */
typedef struct aim_state_interaction_atom {
    int32_t atom_index;
    double  q_trans;          /* electronic transition charge -int_{Omega_A} rho^{01}(r) dV */
    double  dipole_local[3];  /* electronic transition dipole -int_{Omega_A} (r - R_A) rho^{01} dV */
    double  dipole_flux_ct[3];/* inter-basin charge-transfer flux (R_A - R_CoC) * q_trans */
    double  dipole_total[3];  /* dipole_local + dipole_flux_ct */
    double  mag_dipole_local[3];
    double  mag_dipole_flux[3];
    double  mag_dipole_total[3];
} aim_state_interaction_atom;

typedef struct aim_state_interaction_report {
    int32_t n_atoms;
    double  delta_E_au;
    double  overlap_01;
    double  sum_q_trans;
    double  mu_length_exact[3];
    double  mu_length_basin_sum[3];
    double  p_velocity_exact[3];
    double  m_magnetic_exact[3];
    double  m_magnetic_basin_sum[3];
    double  oscillator_strength_len;
    double  rotatory_strength_cgs_au;
    double  closure_error_mu;
    double  closure_error_mag;
} aim_state_interaction_report;

AIM_API int32_t aim_eval_state_interaction(
    aim_ctx *ctx,
    const aim_wfn *wfn_0,
    const aim_wfn *wfn_1,
    const double *tdm_ao_opt, /* nullable [nao * nao]; NULL constructs a model frontier transition of the one-electron core Hamiltonian */
    double delta_E_au,
    aim_state_interaction_atom *atoms_out,
    aim_state_interaction_report *rep_out);

/* London-orbital coupled Hartree–Fock response of a field-free, real, closed-shell
 * stationary determinant or a one-electron ground state. Other states return
 * AIM_ERR_UNSUPPORTED. The molecular moment is the analytic AO integral of
 * (r-R_CoC) x j^(B)/(2c), in Gaussian Hartree atomic units. Multiplication by
 * c^2 gives the conventional atomic units of magnetizability. The finite-basis
 * energy curvature additionally contains London-basis derivative terms. */
typedef struct aim_magnetic_atom_result {
    int32_t atom_index;
    double  chi_iso_local_au;          /* Keith local basin moment (r - R_A) x J^(B) */
    double  chi_iso_flux_au;           /* AIM IAS current-transfer flux correction (R_A - R_CoC) x F_A */
    double  chi_iso_total_au;          /* local + flux */
    double  chi_zz_local_au;
    double  chi_zz_flux_au;
    double  chi_zz_total_au;
    double  nmr_sigma_iso_ppm;         /* total isotropic Biot-Savart shielding at nucleus N */
    double  nmr_sigma_intra_basin_ppm; /* intra-basin contribution N <- Omega_N */
    double  nmr_sigma_neighbor_flux_ppm; /* sum_{A != N} sigma(N <- Omega_A) */
} aim_magnetic_atom_result;

typedef struct aim_magnetic_response_report {
    int32_t n_atoms;
    double  chi_iso_mol_au;
    double  chi_iso_keith_local_sum_au;
    double  chi_iso_flux_corr_sum_au;
    double  chi_zz_mol_au;
    double  chi_zz_keith_local_sum_au;
    double  chi_zz_flux_corr_sum_au;
    double  keith_local_fraction;      /* sum(local_zz) / chi_zz_mol when |chi_zz_mol| > 0 */
    double  closure_error_chi; /* tensor L1 difference: basin cubature versus analytic molecular moment */
    double  smallest_rotation_curvature_ha; /* NaN if no occupied–virtual pairs */
    int32_t n_negative_rotation_curvatures; /* nonzero on a magnetically unstable RHF branch */
} aim_magnetic_response_report;

AIM_API int32_t aim_eval_magnetic_response(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_magnetic_atom_result *atoms_out,
    double *nmr_basin_matrix_ppm_out, /* nullable [n_atoms * n_atoms]: target N x source basin A */
    aim_magnetic_response_report *rep_out);

/* Origin-invariant coupled-perturbed RHF / 1e electric polarizability with exact
 * Leibniz-Reynolds moving-IAS boundary transport and 2D IAS conductance flux.
 * Supports multi-attractor wavefunctions including non-nuclear attractors (NNAs). */
typedef struct aim_electric_basin_result {
    int32_t basin_index;
    int32_t atom_index;              /* 0..n_atoms-1 for nuclear basin, -1 for NNA */
    double  nuclear_charge;          /* Z_A for nuclear basin, 0.0 for NNA */
    double  center[3];               /* R_A (nucleus or field-free NNA maximum) */
    double  N;
    double  q;
    double  dipole_pol[3];           /* -int_{Omega_A} (r - R_A) rho dV */
    double  dipole_bond_flux[3];     /* origin-invariant 2D IAS conductance charge-flux dipole */
    double  dq_dE[3];                /* d q(Omega_A) / d E_j = -(dN_bulk_dE[j] + dN_ias_dE[j]) */
    double  dN_bulk_dE[3];           /* int_{Omega_A} (d rho / d E_j) dV */
    double  dN_ias_dE[3];            /* oint_{partial Omega_A} rho (dx_IAS / d E_j . n_A) dS */
    double  alpha_bulk[9];           /* -int_{Omega_A} (r_i - R_{A,i}) (d rho / d E_j) dV */
    double  alpha_ias_surface[9];    /* -oint_{partial Omega_A} (x_i - R_{A,i}) rho (dx_IAS / d E_j . n_A) dS */
    double  alpha_pol[9];            /* alpha_bulk + alpha_ias_surface */
    double  alpha_ct_flux[9];        /* origin-invariant 2D IAS / relative-vector charge-flux term */
    double  alpha_total[9];          /* alpha_pol + alpha_ct_flux (strictly origin-invariant per basin) */
    double  alpha_iso;               /* (alpha_total[0] + alpha_total[4] + alpha_total[8]) / 3 */
} aim_electric_basin_result;

typedef struct aim_electric_response_report {
    int32_t n_atoms;
    int32_t n_basins;
    int32_t n_non_nuclear;
    double  net_charge;
    double  mu_mol_exact[3];
    double  alpha_mol_exact[9];
    double  alpha_iso_mol_exact;
    double  alpha_aniso_mol_exact;
    double  alpha_basin_sum[9];
    double  alpha_pol_sum[9];
    double  alpha_ct_flux_sum[9];
    double  closure_error_alpha;
    double  closure_error_charge_deriv;
    double  smallest_rotation_curvature_ha;
    int32_t n_negative_rotation_curvatures;
    /* A refusal with AIM_ERR_PRECISION because the rotation Hessian has a mode that the data cannot tell from a null mode
     * (|eigenvalue| not above 1e-8 of the largest) fills smallest_rotation_curvature_ha and names the mode here: the
     * occupied orbital and the virtual orbital (from 0, the first virtual being 0) with the largest weight in it, its
     * eigenvalue in hartree and its ratio to the largest eigenvalue. A response that succeeds sets the two indices to -1. */
    int32_t null_mode_occupied;
    int32_t null_mode_virtual;
    double  null_mode_eigenvalue_ha;
    double  null_mode_ratio;
} aim_electric_response_report;

AIM_API int32_t aim_eval_electric_response(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t max_basins,
    aim_electric_basin_result *basins_out, /* nullable [max_basins] */
    double *ias_conductance_out,           /* nullable [max_basins * max_basins] */
    aim_electric_response_report *rep_out);

/* Five-Class Classic AIM Literature Benchmark Corpus (Bader, Laidig, Keith, & Oviedo Revisited) */
enum aim_corpus_class {
    AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES = 1,
    AIM_CORPUS_CLASS_MULTIPLE_BONDS     = 2,
    AIM_CORPUS_CLASS_CH2_TRANSFER       = 3,
    AIM_CORPUS_CLASS_NNA_IONIC          = 4,
    AIM_CORPUS_CLASS_CHARGED_IONS       = 5
};

typedef struct aim_corpus_entry_spec {
    int32_t index;
    int32_t corpus_class;
    int32_t n_atoms;
    int32_t net_charge;
    int32_t multiplicity;
    int32_t expected_nna;
    char    slug[32];
    char    formula[32];
    char    focus_note[128];
    double  nuclear_charges[16];
    double  coordinates_bohr[48];
} aim_corpus_entry_spec;

typedef struct aim_corpus_entry_result {
    int32_t index;
    int32_t corpus_class;
    int32_t n_atoms;
    int32_t n_basins;
    int32_t n_non_nuclear;
    int32_t n_unconverged_basins;
    int32_t cp_counts_nbrc[4];
    int32_t cp_euler;
    double  scf_energy_ha;
    double  n_electrons;
    double  sum_N;
    double  closure_residual_N;
    double  sum_L_ha;
    double  max_abs_L_ha;
    double  sum_E_bie_ha;
    double  closure_residual_bie_ha;
    double  max_bcp_ellipticity;
    double  min_bcp_laplacian;
    double  max_bcp_laplacian;
    double  zero_ode_rms_zf_cos;
    double  zero_ode_N_elec;
    double  zero_ode_closure_N;
    double  alpha_iso_mol_au;
    double  alpha_closure_err;
    double  max_origin_shift_basin_diff;
    double  mol_alpha_zz_from_scf;
    double  bie_internal_zz_curvature;
    aim_atom_result basins[16];
    aim_electric_basin_result electric_basins[16];
} aim_corpus_entry_result;

typedef struct aim_ch2_transferability_report {
    double ch4_scf_ha;
    double c2h6_scf_ha;
    double c3h8_scf_ha;
    double c4h10_scf_ha;
    double c6h6_scf_ha;
    double c3h8_ch2_N;
    double c4h10_ch2_N;
    double diff_32_N;
    double diff_43_N;
    double c3h8_ch2_G_ha;
    double c4h10_ch2_G_ha;
    double diff_32_G_ha;
    double diff_43_G_ha;
    double c3h8_ch2_E_bie_ha;
    double c4h10_ch2_E_bie_ha;
    double diff_32_E_bie_ha;
    double diff_43_E_bie_ha;
    double c3h8_ch2_alpha_iso;
    double c4h10_ch2_alpha_iso;
    double diff_32_alpha_iso;
    double diff_43_alpha_iso;
    double c6h6_ch_unit_N;
    double c6h6_ch_unit_G_ha;
    double c6h6_ch_unit_E_bie_ha;
    double c6h6_ch_unit_alpha_iso;
    double transfer_spread_N;
    double transfer_spread_G_ha;
    double transfer_spread_alpha_iso;
} aim_ch2_transferability_report;

AIM_API int32_t aim_corpus_count(void);
AIM_API int32_t aim_corpus_get(int32_t index, aim_corpus_entry_spec *spec_out);
AIM_API int32_t aim_corpus_find(const char *slug, int32_t corpus_class_opt, aim_corpus_entry_spec *spec_out);

AIM_API aim_wfn *aim_corpus_build_wfn(
    aim_ctx *ctx,
    int32_t index,
    const double shift_bohr_opt[3],
    const double electric_field_opt[3],
    double *scf_energy_out);

AIM_API int32_t aim_corpus_evaluate_entry(
    aim_ctx *ctx,
    int32_t index,
    int32_t compute_bie,
    int32_t compute_zero_ode,
    int32_t compute_electric,
    int32_t verify_origin_shift,
    int32_t compute_bie_curvature,
    aim_corpus_entry_result *res_out);

/* The same two in a named Gaussian basis (basis_name_opt: as aim_wfn_from_geometry_basis_field takes it, e.g. "cc-pvdz", which has
 * H to Ne), where the entry's lowest closed-shell state is the stable one; NULL or "" is the compact built-in basis of
 * aim_wfn_from_geometry, and the two functions above call these with it. They return NULL (AIM_ERR_CONVERGE) when the basis has no
 * entry for an element of the molecule or the SCF does not converge. compute_bie of the evaluation is 1 for the basin integration
 * by rays with the basin interaction energies, 0 for the natural flow (by rays without the energies for an entry that expects a
 * non-nuclear attractor), and 2 for the rays without the energies for any entry, the basin integration that needs only the
 * populations and the kinetic integrals when the natural flow does not converge in a basis. Added in 1.1.1. */
AIM_API aim_wfn *aim_corpus_build_wfn_basis(
    aim_ctx *ctx,
    int32_t index,
    const char *basis_name_opt,
    const double shift_bohr_opt[3],
    const double electric_field_opt[3],
    double *scf_energy_out);

AIM_API int32_t aim_corpus_evaluate_entry_basis(
    aim_ctx *ctx,
    int32_t index,
    const char *basis_name_opt,
    int32_t compute_bie,
    int32_t compute_zero_ode,
    int32_t compute_electric,
    int32_t verify_origin_shift,
    int32_t compute_bie_curvature,
    aim_corpus_entry_result *res_out);

AIM_API int32_t aim_corpus_eval_ch2_transferability(
    aim_ctx *ctx,
    int32_t compute_bie,
    aim_ch2_transferability_report *rep_out);

/* Isotope Table, EPR Hyperfine A_N, Ramsey NMR J_AB, & Nuclear-Spin AB/ABX Spectra */
typedef struct aim_nuclear_isotope_info {
    int32_t atomic_number;
    int32_t mass_number;
    int32_t two_spin_I;
    double  spin_I;
    double  g_nuclear;
    double  gamma_mhz_per_t;
    char    symbol[8];
} aim_nuclear_isotope_info;

AIM_API int32_t aim_nuclear_isotope_lookup(
    int32_t atomic_number,
    int32_t mass_number_opt, /* <= 0 selects default NMR/EPR-active isotope */
    aim_nuclear_isotope_info *info_out);

/* Nuclear masses are keyed by an explicit nuclide (Z,A); this lookup never chooses a default isotope. AME2020
 * supplies neutral-atom masses and standard uncertainties. For nuclides without a direct CODATA bare-nucleus mass,
 * AIM converts the AME atomic mass with the published approximate total-electron-binding correction. The returned
 * mass and its standard uncertainty are in electron masses; the electronic-binding RMS field is a separate model
 * diagnostic and is not folded into that standard uncertainty. The AME and CODATA m_e/u uncertainty components are
 * combined in quadrature; no cross-source covariance is supplied. */
enum aim_nuclear_mass_source {
    AIM_NUCLEAR_MASS_SOURCE_CODATA_2022_BARE = 1,
    AIM_NUCLEAR_MASS_SOURCE_AME2020_CONVERTED = 2
};

enum aim_nuclear_mass_flags {
    AIM_NUCLEAR_MASS_FLAG_AME_ESTIMATED = 1u << 0, /* AME '#' marker: estimated, non-experimental mass value */
    AIM_NUCLEAR_MASS_FLAG_ELECTRON_BINDING_APPROX = 1u << 1,
    AIM_NUCLEAR_MASS_FLAG_ELECTRON_BINDING_MODEL_OUTSIDE_RANGE = 1u << 2
};

typedef struct aim_nuclear_mass_info {
    int32_t atomic_number;
    int32_t mass_number;
    uint32_t source; /* enum aim_nuclear_mass_source */
    uint32_t flags;  /* enum aim_nuclear_mass_flags bit set */
    double nuclear_mass_me; /* nominal bare nuclear mass in electron masses */
    double nuclear_mass_uncertainty_me; /* propagated CODATA/AME standard uncertainty; excludes binding-model RMS */
    double nuclear_mass_systematic_rms_me; /* mass-equivalent of electron_binding_model_rms_ha; NAN outside fit range */
    double atomic_mass_u; /* AME2020 neutral-atom mass in unified atomic mass units */
    double atomic_mass_uncertainty_u; /* AME2020 standard uncertainty in unified atomic mass units */
    double electron_binding_ha; /* approximate total neutral-atom electron binding energy */
    double electron_binding_model_rms_ha; /* 150 eV global RMS through Z=106; NAN above */
} aim_nuclear_mass_info;

AIM_API int32_t aim_nuclear_mass_lookup(
    int32_t atomic_number,
    int32_t mass_number,
    aim_nuclear_mass_info *info_out);

AIM_API const char *aim_nuclear_mass_source_name(uint32_t source);

typedef struct aim_epr_nucleus_result {
    int32_t atom_index;
    int32_t mass_number;
    int32_t two_spin_I;
    double  g_nuclear;
    double  spin_density_at_nuc;
    double  A_fc_mhz;
    double  A_sd_mhz[9];
    double  A_pso_mhz[9];
    double  A_total_mhz[9];
    double  A_iso_mhz;
    double  A_aniso_mhz[3];
    double  A_intra_basin_iso_mhz;
    double  A_ias_flux_iso_mhz;
    double  closure_error_iso_mhz;
} aim_epr_nucleus_result;

typedef struct aim_epr_hyperfine_report {
    int32_t n_atoms;
    int32_t n_basins;
    int32_t n_non_nuclear;
    int32_t two_spin_S;
    double  s2_expectation;
    double  spin_contamination;
    double  max_closure_error_mhz;
    double  hsf_vs_cusp_max_err_mhz;
} aim_epr_hyperfine_report;

AIM_API int32_t aim_eval_epr_hyperfine(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const int32_t *mass_numbers_opt, /* nullable [n_atoms] */
    int32_t max_basins,
    aim_epr_nucleus_result *nuclei_out, /* [n_atoms] */
    double *basin_matrix_iso_mhz_out,   /* nullable [n_atoms * max_basins] */
    aim_epr_hyperfine_report *rep_out);

typedef struct aim_4c_epr_nucleus_result {
    int32_t atom_index;
    int32_t mass_number;
    double  g_nuclear;
    double  A_4c_mol_mhz[9];
    double  A_4c_reg_sum_mhz[9];
    double  A_4c_iso_mol_mhz;
    double  A_4c_iso_reg_sum_mhz;
    double  A_4c_intra_iso_mhz;
    double  A_4c_ias_flux_iso_mhz;
    double  d_mol_native_iso_mhz;
    double  d_reg_mol_iso_mhz;
    double  d_reg_native_iso_mhz;
} aim_4c_epr_nucleus_result;

AIM_API int32_t aim_eval_4c_epr_hyperfine(
    aim_ctx *ctx,
    const aim_wfx_4c_density *d4,
    double effective_spin_S,
    const int32_t *mass_numbers_opt, /* nullable [real_n_atoms] */
    const double *host_A_mhz_9n_opt, /* nullable [9 * real_n_atoms] */
    int32_t max_basins,
    aim_4c_epr_nucleus_result *nuclei_out, /* [real_n_atoms] */
    double *basin_matrix_iso_mhz_out,      /* nullable [real_n_atoms * max_basins] */
    aim_epr_hyperfine_report *rep_out);

typedef struct aim_nmr_j_pair_result {
    int32_t atom_a;
    int32_t atom_b;
    int32_t mass_a;
    int32_t mass_b;
    double  distance_bohr;
    double  J_dso_hz[9];
    double  J_pso_hz[9];
    double  J_fc_hz[9];
    double  J_sd_hz[9];
    double  J_fc_sd_cross_hz[9];
    double  J_total_hz[9];
    double  J_dso_iso_hz;
    double  J_pso_iso_hz;
    double  J_fc_iso_hz;
    double  J_sd_iso_hz;
    double  J_iso_hz;
    double  K_iso_si_1e19;
    double  J_intra_ab_iso_hz;
    double  J_bridge_other_iso_hz;
    double  closure_error_iso_hz;
} aim_nmr_j_pair_result;

typedef struct aim_nmr_j_report {
    int32_t n_atoms;
    int32_t n_basins;
    int32_t n_non_nuclear;
    int32_t n_pairs;
    double  max_closure_error_hz;
    double  smallest_singlet_curvature_ha;
    double  smallest_triplet_curvature_ha;
    int32_t n_negative_curvatures;
} aim_nmr_j_report;

AIM_API int32_t aim_eval_nmr_j_coupling(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const int32_t *mass_numbers_opt, /* nullable [n_atoms] */
    int32_t max_pairs,
    int32_t max_basins,
    aim_nmr_j_pair_result *pairs_out,   /* nullable [max_pairs] */
    double *pair_basin_iso_hz_out,      /* nullable [max_pairs * max_basins] */
    aim_nmr_j_report *rep_out);

#define AIM_NMR_MAX_ACTIVE_SPINS 8

typedef struct aim_nmr_spin_site {
    int32_t atomic_number;
    int32_t mass_number;
    double  sigma_iso_ppm;
    double  sigma_ref_ppm;
    double  shift_delta_ppm;
    char    label[16];
} aim_nmr_spin_site;

typedef struct aim_nmr_transition_line {
    double  frequency_hz;
    double  offset_from_mean_larmor_hz;
    double  intensity;
    int32_t upper_state;
    int32_t lower_state;
} aim_nmr_transition_line;

typedef struct aim_nmr_spectrum_report {
    int32_t n_spins;
    int32_t hilbert_dim;
    int32_t n_lines;
    double  field_tesla;
    double  min_delta_nu_over_j;
    double  total_intensity;
    double  site_larmor_hz[AIM_NMR_MAX_ACTIVE_SPINS];
    char    regime_label[32];
} aim_nmr_spectrum_report;

AIM_API int32_t aim_solve_nmr_spin_spectrum(
    int32_t n_spins,
    const aim_nmr_spin_site *sites,
    const double *j_iso_hz_matrix, /* [n_spins * n_spins] symmetric */
    double field_tesla,
    int32_t max_lines,
    aim_nmr_transition_line *lines_out,
    aim_nmr_spectrum_report *rep_out);

AIM_API int32_t aim_eval_nmr_abx_molecule(
    aim_ctx *ctx,
    const aim_wfn *wfn_opt,
    int32_t n_selected_atoms,
    const int32_t *atom_indices_0based,
    const int32_t *mass_numbers_opt,
    const double *host_sigma_ppm_opt,
    const double *host_j_iso_hz_opt,
    double field_tesla,
    int32_t max_lines,
    aim_nmr_spin_site *sites_out,
    aim_nmr_transition_line *lines_out,
    aim_nmr_spectrum_report *rep_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_OBSERVABLES_H */

/* include/aim/gasscf_ensemble.h */
/*
 * aim/gasscf_ensemble.h — State-averaged, multistate GASSCF API
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GASSCF_ENSEMBLE_H
#define AIM_GASSCF_ENSEMBLE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct aim_gasscf_ensemble_spec aim_gasscf_ensemble_spec;
typedef struct aim_gasscf_ensemble_result aim_gasscf_ensemble_result;
typedef struct aim_gasscf_ensemble_symmetry_catalog aim_gasscf_ensemble_symmetry_catalog;

/* Exact identities generated for the certified finite spatial group of a
 * scalar seed wavefunction. The strings borrow storage from the catalog and
 * remain valid until it is destroyed. `irrep` is an opaque token tied to the
 * exact operation-table fingerprint; it is not a conventional point-group
 * irrep label. `component_count` is the number of partner components that the
 * current real matrix-unit CI projector can address (zero means component
 * requests for this irrep are unsupported). */
typedef struct aim_gasscf_ensemble_symmetry_identity {
    const char *symmetry_group;
    const char *symmetry_fingerprint;
    const char *irrep;
    int32_t irrep_dimension;
    int32_t partner_count;
    int32_t component_count;
} aim_gasscf_ensemble_symmetry_identity;

/* Build the same exact finite-group representation used by the joint GASSCF
 * route, without constructing an active-space Hamiltonian. This requires
 * `sym.mode=auto` and refuses exact continuous axial groups. It describes the
 * certified spatial Hamiltonian of `seed_wfn`; it does not certify a proposed
 * GAS/orbital frame or prove that a requested CI sector is present. The solve
 * performs those active-space and determinant checks. A successful catalog
 * owns all returned identity strings. On failure `*catalog_out` is NULL. */
AIM_API int32_t aim_gasscf_ensemble_symmetry_catalog_create(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    aim_gasscf_ensemble_symmetry_catalog **catalog_out);
/* Build identities for the exact finite stabilizer of the orbital spaces
 * selected by `space_spec`, using the same basis reconstruction, automatic
 * GAS selection and orbital-space closure checks as the joint solver. For an
 * automatic GAS layout, set `space_spec->multiplicity` to the scalar target
 * multiplicity, or to the largest multiplicity requested by a later ensemble;
 * explicit GAS layouts do not use that field to choose the spaces. Solver
 * tolerances and accept_unconverged do not affect this catalog. The query does
 * not solve CI roots. Exact continuous axial stabilizers and uncertifiable
 * finite subgroups return AIM_ERR_UNSUPPORTED. The original seed-only catalog
 * remains the query for the full certified finite Hamiltonian group. */
AIM_API int32_t aim_gasscf_ensemble_symmetry_catalog_create_for_spec(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    const aim_gasscf_spec *space_spec,
    aim_gasscf_ensemble_symmetry_catalog **catalog_out);
AIM_API void aim_gasscf_ensemble_symmetry_catalog_destroy(
    aim_gasscf_ensemble_symmetry_catalog *catalog);
AIM_API size_t aim_gasscf_ensemble_symmetry_catalog_irrep_count(
    const aim_gasscf_ensemble_symmetry_catalog *catalog);
AIM_API int32_t aim_gasscf_ensemble_symmetry_catalog_operation_count(
    const aim_gasscf_ensemble_symmetry_catalog *catalog);
/* Parent geometry metadata is separate from the finite identity group. An
 * order of -1 denotes an exact continuous axial parent; the operation count
 * remains the finite subgroup whose irrep tokens appear in this catalog. */
AIM_API const char *aim_gasscf_ensemble_symmetry_catalog_parent_group(
    const aim_gasscf_ensemble_symmetry_catalog *catalog);
AIM_API int32_t aim_gasscf_ensemble_symmetry_catalog_parent_order(
    const aim_gasscf_ensemble_symmetry_catalog *catalog); /* -1 for an exact continuous axial parent */
AIM_API int32_t aim_gasscf_ensemble_symmetry_catalog_identity(
    const aim_gasscf_ensemble_symmetry_catalog *catalog,
    size_t index,
    aim_gasscf_ensemble_symmetry_identity *identity_out);

enum aim_gasscf_root_ordinal_kind {
    AIM_GASSCF_ORDINAL_UNSPECIFIED = 0,
    AIM_GASSCF_ORDINAL_SECTOR_LOCAL = 1,
    AIM_GASSCF_ORDINAL_NATIVE_ROOT = 2
};

/* A request is one state in the ensemble, in caller order. An optional state_id
 * is a caller-stable, nonnegative, file-local ID; when absent, request index is
 * used. Either all requests provide IDs or none do. `symmetry_group`,
 * `symmetry_fingerprint`, `irrep`, and `spin_sector` are opaque, exact,
 * case-sensitive labels. A symmetry fingerprint identifies the exact certified
 * operation table when a generated irrep index is not stable across runs.
 * They may name one-dimensional, non-Abelian, double-group, or other sectors;
 * aim does not combine labels with a one-dimensional XOR rule.
 *
 * A present multiplicity (2S+1) denotes an exact spin sector for a spin-free
 * Hamiltonian. With spin-orbit coupling, leave it absent unless it is only a
 * requested spin character; the result reports spin character probabilities
 * separately and does not claim that multiplicity is conserved.
 *
 * Sector-local ordinals are zero-based. Native-root ordinals must record their
 * producer's explicit zero- or one-based convention. `raw_weight` is preserved
 * verbatim, including exact zero (and is the value stored in the RDM state
 * catalog's ensemble_weight); normalized weights are derived by the spec.
 * A zero-weight request remains a requested state and is solved/reported, while
 * contributing zero to the state-average objective and aggregate RDMs. Only
 * positive-weight requests determine the ensemble symmetry and its required
 * complete, equally weighted partner closure; a tracked zero-weight root does
 * not reduce that weighted state symmetry.
 * For finite groups, a request with an explicit irrep/component also requires
 * the common orbital frame to retain the full certified orbital/GAS action
 * that defines its exact CI projector. This is a frame-feasibility condition
 * even when the request has zero weight; zero weight still contributes no
 * objective or ensemble RDM weight. Unlabelled roots may follow a smaller
 * certified positive-weight state subgroup.
 *
 * `selected` selects this pure state as the preferred state-specific export.
 * It does not control ensemble membership or weight. At most one request may
 * be selected. */
typedef struct aim_gasscf_state_request {
    int32_t has_state_id;
    int64_t state_id;
    int32_t has_multiplicity;
    int32_t multiplicity;
    const char *symmetry_group;
    const char *symmetry_fingerprint;
    const char *irrep;
    int32_t irrep_dimension;          /* 0 unknown; otherwise representation dimension */
    int32_t irrep_component;          /* -1 unspecified; otherwise zero-based component */
    const char *spin_sector;
    int32_t ordinal_kind;             /* enum aim_gasscf_root_ordinal_kind */
    int64_t ordinal;                  /* -1 when ordinal_kind is unspecified */
    int32_t ordinal_index_base;       /* -1 unspecified; 0 or 1 for native roots */
    double raw_weight;
    int32_t selected;
} aim_gasscf_state_request;

/* A named complete finite-group multiplet request. One logical request asks
 * for all `irrep_dimension` real partner states of the exact opaque irrep.
 * `multiplet_ordinal` is zero-based within the requested (spin, GAS, irrep)
 * sector; the solver expands it to roots d*m through d*m+d-1 in the central
 * isotypic sector. No partner component or basis is named, so the request is
 * gauge-independent and supports real, complex-type and quaternionic-type
 * generated irreps. `raw_weight` is the total weight of the multiplet and is
 * divided equally among its partner states. Member state rows are returned in
 * deterministic ordinal order with irrep_component == -1; their individual
 * wavefunctions are basis-dependent within the bundle. The aggregate WFN is
 * formed from their equal-weight RDM average. */
typedef struct aim_gasscf_multiplet_request {
    int32_t has_bundle_id;
    int64_t bundle_id;
    int32_t has_multiplicity;
    int32_t multiplicity;
    const char *symmetry_group;
    const char *symmetry_fingerprint;
    const char *irrep;
    int32_t irrep_dimension;
    int64_t multiplet_ordinal;
    double raw_weight;
} aim_gasscf_multiplet_request;

typedef struct aim_gasscf_ensemble_options {
    int32_t require_symmetry_restored; /* 1 requires complete equal-weight partners among positive-weight requests */
} aim_gasscf_ensemble_options;

/* The common active-space and convergence settings are copied. Its
 * `multiplicity` must be zero because each requested root carries its own spin
 * identity. State requests and their optional strings are deep-copied. */
AIM_API int32_t aim_gasscf_ensemble_spec_create(
    const aim_gasscf_spec *common_spec,
    size_t n_states,
    const aim_gasscf_state_request *states,
    const aim_gasscf_ensemble_options *options,
    aim_gasscf_ensemble_spec **spec_out);
/* Construct a state-average spec from complete named multiplets. This route
 * always requests symmetry restoration and rejects duplicate bundle IDs,
 * duplicate exact identities/ordinals, ambiguous identities and overflow in
 * the d*m root expansion. `state_count` reports the expanded partner count. */
AIM_API int32_t aim_gasscf_ensemble_spec_create_multiplets(
    const aim_gasscf_spec *common_spec,
    size_t n_multiplets,
    const aim_gasscf_multiplet_request *multiplets,
    aim_gasscf_ensemble_spec **spec_out);
/* One request: the lowest state of the totally symmetric irrep (Sigma+, or Sigma_g+) of the exact axial group of the seed,
 * of the given multiplicity, with weight one: "the symmetric ground state" of a linear molecule, by name. The seed must keep
 * the group on its orbitals: use aim_wfn_from_geometry_target(..., AIM_SCF_TARGET_FULL_GROUP, ...) for the compact built-in
 * basis, where the lowest stationary determinant of HF, CO and the like breaks it (a seed that does not keep it, or a
 * molecule that is not linear, returns AIM_ERR_UNSUPPORTED with the detail "symmetric_ground_unavailable"). The common
 * specification has multiplicity zero, as for aim_gasscf_ensemble_spec_create. The lowest root of the whole spin sector can
 * belong to another irrep and then is not the state of the molecule (a Delta state of HF in CAS(8,5) of the compact basis);
 * this request is the one that the symmetric partitions of the library mean. */
AIM_API int32_t aim_gasscf_ensemble_spec_create_symmetric_ground(
    const aim_wfn *seed_wfn, const aim_gasscf_spec *common_spec, int32_t multiplicity,
    aim_gasscf_ensemble_spec **spec_out);
AIM_API void aim_gasscf_ensemble_spec_destroy(aim_gasscf_ensemble_spec *spec);
AIM_API size_t aim_gasscf_ensemble_spec_state_count(const aim_gasscf_ensemble_spec *spec);
/* A multiplet's request and expanded state range are stable for the lifetime
 * of the spec. For ordinary state specs the multiplet count is zero and every
 * state-to-multiplet query returns -1. */
AIM_API size_t aim_gasscf_ensemble_spec_multiplet_count(const aim_gasscf_ensemble_spec *spec);
AIM_API int32_t aim_gasscf_ensemble_spec_multiplet_request(
    const aim_gasscf_ensemble_spec *spec,
    size_t multiplet_index,
    aim_gasscf_multiplet_request *request_out);
AIM_API int32_t aim_gasscf_ensemble_spec_multiplet_state_range(
    const aim_gasscf_ensemble_spec *spec,
    size_t multiplet_index,
    size_t *first_state_out,
    size_t *state_count_out);
AIM_API int32_t aim_gasscf_ensemble_spec_state_multiplet_index(
    const aim_gasscf_ensemble_spec *spec,
    size_t state_index);
/* Returned label pointers borrow storage from `spec` and remain valid until it
 * is destroyed. Request order and caller IDs are retained exactly. */
AIM_API int32_t aim_gasscf_ensemble_spec_state_request(
    const aim_gasscf_ensemble_spec *spec,
    size_t index,
    aim_gasscf_state_request *request_out);
AIM_API double aim_gasscf_ensemble_spec_normalized_weight(
    const aim_gasscf_ensemble_spec *spec,
    size_t index);
AIM_API int32_t aim_gasscf_ensemble_spec_requires_symmetry_restored(
    const aim_gasscf_ensemble_spec *spec);

typedef struct aim_gasscf_spin_character {
    int32_t multiplicity;             /* 2S+1 character label, not necessarily conserved */
    double probability;               /* nonnegative projection weight */
} aim_gasscf_spin_character;

typedef struct aim_gasscf_ensemble_state_info {
    size_t request_index;
    int64_t state_id;
    int32_t has_multiplicity;
    int32_t multiplicity;             /* exact only when has_multiplicity is 1 */
    const char *requested_symmetry_group;
    const char *resolved_symmetry_group;
    const char *requested_symmetry_fingerprint;
    const char *resolved_symmetry_fingerprint;
    const char *requested_irrep;      /* borrowed from result; NULL when request was unconstrained */
    const char *resolved_irrep;       /* borrowed from result; NULL when unresolved */
    int32_t irrep_dimension;
    int32_t irrep_component;
    const char *requested_spin_sector;/* borrowed from result */
    const char *resolved_spin_sector; /* borrowed from result */
    int32_t ordinal_kind;
    int64_t ordinal;
    int32_t ordinal_index_base;
    int32_t has_resolved_sector_ordinal;
    int64_t resolved_sector_ordinal;  /* zero-based rank in the sector defined by the selected solver */
    double raw_weight;
    double normalized_weight;
    int32_t selected;
    int32_t solved;
    int32_t converged;
    int32_t status;
    int32_t has_physical_energy;
    double physical_energy_hartree;
    int32_t has_solver_root_value;
    double solver_root_value_hartree; /* root value used by solver, before physical total-energy reporting */
    int32_t has_s2_expectation;
    double s2_expectation;
    int32_t has_root_follow_overlap;
    double root_follow_overlap;       /* absolute overlap magnitude in [0, 1] */
    size_t n_spin_characters;
    const aim_gasscf_spin_character *spin_characters; /* borrowed until result destruction */
    char detail[200];
} aim_gasscf_ensemble_state_info;

typedef struct aim_gasscf_ensemble_report {
    int32_t converged;
    int32_t symmetry_restored;        /* positive-weight partner multiplets were complete, equal-weight and verified */
    int32_t iterations;
    size_t n_states;
    int32_t n_inactive;
    int32_t n_active_orbitals;
    int32_t n_active_electrons;
    int32_t has_aggregate_energy;
    double aggregate_energy_hartree;  /* normalized weighted sum of physical root energies */
    int32_t has_orbital_objective;
    double orbital_objective_hartree; /* normalized weighted sum of solver root values */
    int32_t has_orbital_grad_max;
    double orbital_grad_max;
    int32_t status;
    char detail[200];
} aim_gasscf_ensemble_report;

/* Experimental preview for 0.0.4: run a joint state-averaged GASSCF optimization. A successful result owns one
 * state-specific WFN per solved request, including that root's own RDMs, plus
 * a separate aggregate WFN. Zero-weight roots remain in the result and retain
 * their own WFN/RDM; their normalized weight is exactly zero.
 *
 * The aggregate WFN represents rho_ens = sum_i w_i rho_i and, when exact pair
 * data are available, Gamma2_ens = sum_i w_i Gamma2_i. It never reconstructs
 * the ensemble 2-RDM from the averaged 1-RDM. Its physical energy is the
 * normalized weighted sum of root energies; the optimization objective is
 * reported separately because a solver root value can include a tracking shift.
 *
 * Each result accessor below returns borrowed data valid until result destroy.
 * A NULL result means the solve failed or was not accepted; report_out still
 * records the status and detail when supplied. This joint state-averaged
 * Newton route is outside the stable scalar GASSCF qualification. */
AIM_API aim_gasscf_ensemble_result *aim_wfn_run_gasscf_ensemble(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    const aim_gasscf_ensemble_spec *spec,
    aim_gasscf_ensemble_report *report_out);

/* Static electric response of a clamped-nucleus, spin-free scalar ensemble.
 * The Hamiltonian is H(0) - F.mu. Dipoles include the nuclei and refer to
 * the Cartesian origin. Tensor entry 3*a+b is d<mu_a>/dF_b in atomic units.
 * Each root follows its own CI eigenvector and the common stationary
 * orbitals. A root's expectation derivative along this path can differ
 * from its relaxed energy curvature and need not be symmetric. */
typedef struct aim_gasscf_electric_state {
    int64_t state_id;
    double normalized_weight;
    double dipole_au[3];
    double energy_derivative_au[3];   /* dE_i/dF, including motion of the shared orbitals */
    double dipole_derivative_au[9];
    int32_t ci_tangent_dimension;       /* other states of the same exact spin */
    int32_t negative_ci_gaps;           /* states lower in that spin space */
    double minimum_abs_ci_gap_hartree;  /* NaN when the tangent is empty */
} aim_gasscf_electric_state;

typedef struct aim_gasscf_electric_report {
    int32_t status;
    size_t n_states;
    int32_t n_orbital_pairs;
    int32_t negative_orbital_curvatures; /* negative modes of the reduced response Hessian */
    double dipole_au[3];
    double polarizability_au[9];       /* normalized sum, -d^2 E_ens / dF_a dF_b */
    double minimum_abs_orbital_curvature; /* reduced Hessian, NaN without pairs */
    double orbital_gradient_max;        /* all pairs, including non-scalar irreps */
    double max_gradient_defect;         /* weighted root gradients vs generalized Fock */
    double max_mixed_defect;            /* integral derivative vs transition RDM contraction */
    double max_equation_residual;       /* largest absolute CP equation residual */
    double max_reciprocity_defect;      /* largest absolute ensemble alpha_ab - alpha_ba */
} aim_gasscf_electric_report;

/* Run the same optimization once and solve the joint linear response
 * before releasing the converged integral and determinant workspaces.
 * states_out must hold the request count, in request order, including
 * zero-weight roots. Both electric outputs are required. Only a non-NULL
 * result makes the moments and their derivatives available. The optional
 * report_out describes the optimization. If only the response fails,
 * report_out still records convergence and electric_out->status gives
 * the response failure. Unresolved same-spin degeneracy or singular
 * physical response sets that status to AIM_ERR_PRECISION.
 * This dense route is bounded to 4096 determinants per spin block (the
 * library maximum; the CI resolvent is the full spectrum of the block, which
 * costs minutes at the bound) and 4096 nonredundant orbital rotations. */
AIM_API aim_gasscf_ensemble_result *aim_wfn_run_gasscf_ensemble_electric(
    aim_ctx *ctx, const aim_wfn *seed_wfn, const aim_gasscf_ensemble_spec *spec,
    size_t state_capacity, aim_gasscf_electric_state *states_out,
    aim_gasscf_electric_report *electric_out, aim_gasscf_ensemble_report *report_out);
AIM_API void aim_gasscf_ensemble_result_destroy(aim_gasscf_ensemble_result *result);
AIM_API size_t aim_gasscf_ensemble_result_state_count(const aim_gasscf_ensemble_result *result);
AIM_API int32_t aim_gasscf_ensemble_result_state_info(
    const aim_gasscf_ensemble_result *result,
    size_t index,
    aim_gasscf_ensemble_state_info *info_out);
AIM_API int32_t aim_gasscf_ensemble_result_state_request(
    const aim_gasscf_ensemble_result *result,
    size_t index,
    aim_gasscf_state_request *request_out);
AIM_API size_t aim_gasscf_ensemble_result_multiplet_count(const aim_gasscf_ensemble_result *result);
AIM_API int32_t aim_gasscf_ensemble_result_multiplet_request(
    const aim_gasscf_ensemble_result *result,
    size_t multiplet_index,
    aim_gasscf_multiplet_request *request_out);
AIM_API int32_t aim_gasscf_ensemble_result_multiplet_state_range(
    const aim_gasscf_ensemble_result *result,
    size_t multiplet_index,
    size_t *first_state_out,
    size_t *state_count_out);
AIM_API int32_t aim_gasscf_ensemble_result_state_multiplet_index(
    const aim_gasscf_ensemble_result *result,
    size_t state_index);
AIM_API const aim_wfn *aim_gasscf_ensemble_result_state_wfn(
    const aim_gasscf_ensemble_result *result,
    size_t index);
AIM_API const aim_wfn *aim_gasscf_ensemble_result_aggregate_wfn(
    const aim_gasscf_ensemble_result *result);
AIM_API int32_t aim_gasscf_ensemble_result_report(
    const aim_gasscf_ensemble_result *result,
    aim_gasscf_ensemble_report *report_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_GASSCF_ENSEMBLE_H */

/* include/aim/gasscf_magnetic.h */
/*
 * gasscf_magnetic.h — static magnetic response of a state-averaged GAS state (CP-SA-GASSCF, London orbitals)
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GASSCF_MAGNETIC_H_PUBLIC
#define AIM_GASSCF_MAGNETIC_H_PUBLIC


#ifdef __cplusplus
extern "C" {
#endif

/* The first-order response of a converged state-averaged GAS state to a uniform magnetic field B (atomic units, B = b;
 * the Hamiltonian is H(0) + A.p + A^2/2 with A = B x (r - O) / 2, nonrelativistic, spin-free orbital Zeeman term) is
 * purely imaginary. Its variables are the imaginary-symmetric orbital rotations i(E_pq + E_qp) of the non-redundant
 * orbital pairs and one imaginary CI tangent per root; with London (GIAO) orbitals the field moves every basis function
 * by the phase exp(i b k.(r - R)), k = (R - O) x e_b / 2 (CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF). The solution gives the first-order
 * density D1 of every state and of the average, which aim_eval_magnetic_response then uses exactly as it uses the
 * coupled-perturbed Hartree-Fock density: induced current, shielding, the current-moment magnetizability (London) and their
 * basin partition. A single determinant that is a minimum (a CAS(2,1) of a closed shell) reproduces the CPHF response of
 * aim_eval_magnetic_response to rounding.
 *
 * The magnetizability that comes out is always the current-moment magnetizability (London): chi_ab = (1/2c) int (r - R_charge) x
 * j^(b) d3r, the moment of the induced current of the first-order density about the centre of nuclear charge R_charge, whatever
 * the gauge origin O (the aim definition). The induced current is a property of the state, but its integral does not vanish in a
 * finite basis, so a moment about O would follow O: O enters the London phases, the Zeeman term and the diamagnetic term of the
 * current only, and chi, the flux term of the Keith-Bader partition (its lever arm is about R_charge) and every shielding are the
 * same for every O. When london = 0 (common gauge origin), the moment is taken about the gauge origin O so it equals the
 * energy-curvature magnetizability -d2E/dB2 about O. In a finite London basis chi is not -d2E/dB2, which adds the field dependence
 * of the basis (dE/dB = -m + P with a Pulay-type term P; its derivative holds second-order London integrals and the first-order
 * London tensors contracted with the Zeeman term and the first-order density). The two are equal when the basis does not move
 * and the moments are about one point: for the field along the axis of a linear molecule when every centre and O are on the axis
 * and the state keeps the axial symmetry (the London phases vanish for collinear centres in an axial field); and, without London
 * orbitals, for the common gauge origin O. They differ otherwise, perpendicular to the axis with London orbitals (CONVENTIONS.md,
 * Section 9, Magnetic coupled-perturbed state-averaged GASSCF, and the manual give H2, CO and HF against Dalton 2026.0-dev). The
 * energy curvature comes with stream 7b.
 *
 * Degenerate multiplets of the ensemble follow the electric response: equal-weight complete multiplets are analytic, a
 * multiplet with unequal weights (status AIM_ERR_PRECISION, detail "degenerate_cluster_unequal_weights") or with a partner
 * outside the ensemble ("degenerate_partner_outside_ensemble") is refused, as is a singular Schur complement
 * ("mag_null_orbital_mode"). */

typedef struct aim_gasscf_magnetic_options {
    int32_t london;                 /* 1: London (GIAO) orbitals; 0: one common gauge origin. Default 1 */
    int32_t use_gauge_origin;       /* 0: the centre of nuclear charge; 1: gauge_origin (frame of the seed): the origin O of the vector
                                       potential and the London phases; with london=1 the moment stays about R_charge, with london=0 about O */
    double  gauge_origin[3];
    double  degeneracy_tolerance;   /* hartree; <= 0 selects 1e-8 */
    size_t  max_bytes;              /* limit of the dense integral tensor of the extended basis; 0 selects 6 GiB */
    int32_t resolvent;              /* 0: dense up to 1024 determinants, matrix-free above; 1: dense; 2: matrix-free */
    int32_t reserved[7];
} aim_gasscf_magnetic_options;

/* Fill `options` with the defaults: London orbitals (london = 1), the gauge origin at the centre of nuclear charge
 * (use_gauge_origin = 0), degeneracy_tolerance 1e-8 hartree, a 6 GiB limit of the dense extended-basis integral tensor and the
 * resolvent chosen by size (0). A null pointer is ignored. */
AIM_API void aim_gasscf_magnetic_options_default(aim_gasscf_magnetic_options *options);

typedef struct aim_gasscf_magnetic_report {
    int32_t status;
    size_t  n_states;
    int32_t n_orbital_pairs;
    int32_t negative_orbital_curvatures;     /* negative eigenvalues of the Schur-complemented Hessian */
    double  minimum_abs_orbital_curvature;   /* NaN without pairs */
    double  maximum_abs_orbital_curvature;
    int32_t n_multiplets;                    /* degenerate equal-weight multiplets inside the ensemble */
    int32_t diagnostics;                     /* bit 0: negative curvature; 1: mag_small_gap_unequal_weights;
                                                2: mag_quasi_degenerate_multiplet; 3: mag_small_gap_outside_ensemble */
    double  max_equation_residual;           /* orbital equation with the final CI response */
    double  max_ci_residual;                 /* the larger of (a) the residual max|H c - E c| of the CI vectors of the roots (refused
                                                above 1e-6) and (b) the residual of the resolvent equations: absolute (max-norm) with
                                                the dense resolvent; relative to the source, in the norm that MINRES minimizes, with the
                                                matrix-free one (refused above 1e-9) */
    double  orbital_gradient_max;            /* stationarity of the accepted point, all non-redundant pairs */
    double  max_integral_defect;             /* MO integrals of this engine against the solver's active integrals */
    double  max_density_defect;              /* D0 from the orbitals and RDMs against the wavefunction density */
    double  hessian_asymmetry;               /* largest |A_kl - A_lk|: the gradient of the point, not noise */
    double  chi_current_moment_au[9];        /* current-moment magnetizability (London) of the average, Gaussian atomic units,
                                                entry 3 a + b = d m_a / d B_b; not the energy curvature (see above) */
    double  gauge_origin[3];
    int32_t london;
    double  moment_origin[3];                /* origin of the current moment: R_charge for london=1, gauge_origin for london=0 */
    double  min_unequal_weight_gap;          /* smallest gap between ensemble roots of unequal weight, NaN if none */
    double  min_weight_difference_at_gap;    /* weight difference at that gap */
    double  quasi_degenerate_ratio;          /* largest |M_ij| / gap for tol < gap < 1e-4 Ha inside the ensemble */
    double  outside_min_gap;                 /* smallest gap in (tol, 1e-4 Ha) to an outside sector eigenstate, NaN if none */
    double  max_multiplet_zeeman_norm;       /* largest Frobenius norm of a multiplet Zeeman matrix */
    int32_t max_two_spin_S;                  /* largest 2S among weighted roots */
    int32_t orbital_only;                    /* 1 when max_two_spin_S > 0: spin-Zeeman and spin currents are excluded */
    char    detail[200];
} aim_gasscf_magnetic_report;

/* Run the state-averaged optimization of `spec` once and solve the magnetic response before the converged integral and
 * determinant workspaces are released. On success every state WFN and the aggregate WFN of the result carry their
 * response (state-specific and state-averaged D1), which aim_eval_magnetic_response(ctx, wfn, ...) uses in place of the
 * Hartree-Fock one. A NULL result means the optimization or the response failed; magnetic_out->status and report_out
 * say which. */
AIM_API aim_gasscf_ensemble_result *aim_wfn_run_gasscf_ensemble_magnetic(
    aim_ctx *ctx, const aim_wfn *seed_wfn, const aim_gasscf_ensemble_spec *spec,
    const aim_gasscf_magnetic_options *options,
    aim_gasscf_magnetic_report *magnetic_out, aim_gasscf_ensemble_report *report_out);

/* Persistence in aim_h5 (/response/magnetic of the molecule group, schema "aim.magnetic_response.v1"). Write the response that a
 * GASSCF run attached to `wfn` (its first-order density in the extended London basis, the gauge origin, c, the curvature statistics
 * and the convention string), and, when n_atoms > 0, the basin tables of aim_eval_magnetic_response for it: `atoms` (n_atoms
 * entries), the target-by-source shielding matrix `basin_matrix_ppm` (n_atoms x n_atoms, nullable) and the molecular `report`
 * (nullable). Every chi of the record is the current-moment magnetizability (London) and is named so (datasets
 * chi_current_moment_*, with the definition in the dataset chi_definition). An earlier record is replaced. The file must exist (aim_h5_project_create with aim_h5_add_wfn_molecule, or any aim_h5
 * file); "path#mol_id" addresses one molecule. AIM_ERR_ARG without a response on wfn; AIM_ERR_UNSUPPORTED without HDF5.
 *
 * aim_h5_read_magnetic_response reads it back. With a wavefunction it attaches the response to it (replacing one it holds), after
 * checking the AO count (AIM_ERR_RANGE if the response belongs to another basis); aim_eval_magnetic_response then uses it. The
 * tables are copied into atoms_out and basin_matrix_ppm_out (each nullable; the capacity in atoms is atoms_capacity, AIM_ERR_RANGE
 * if the file holds more) and *n_atoms_out is the number stored (0 when the file has the density only). AIM_ERR_UNSUPPORTED
 * when no response is recorded, AIM_ERR_PARSE for a record of another schema or one that disagrees with itself. */
AIM_API int32_t aim_h5_write_magnetic_response(
    const char *h5_path, const aim_wfn *wfn, int32_t n_atoms, const aim_magnetic_atom_result *atoms,
    const double *basin_matrix_ppm, const aim_magnetic_response_report *report);
AIM_API int32_t aim_h5_read_magnetic_response(
    const char *h5_path, aim_wfn *wfn, int32_t atoms_capacity, aim_magnetic_atom_result *atoms_out,
    double *basin_matrix_ppm_out, int32_t *n_atoms_out, aim_magnetic_response_report *report_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_GASSCF_MAGNETIC_H_PUBLIC */

/* include/aim/scene.h */
/*
 * aim/scene.h — Pure-C17 3D Molecular-Graph Scene Tracer & Exporters
 *               (Interactive Web JS, JSON, Publication SVG, Binary ECMA-363 U3D for 3D-PDF)
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_SCENE_H
#define AIM_SCENE_H


#ifdef __cplusplus
extern "C" {
#endif

enum aim_scene_flags {
    AIM_SCENE_INCLUDE_CPS      = 1,
    AIM_SCENE_INCLUDE_BONDS    = 2,
    AIM_SCENE_INCLUDE_GRADFLOW = 4,
    AIM_SCENE_INCLUDE_IAS      = 8,
    AIM_SCENE_INCLUDE_CONTOURS = 16,
    AIM_SCENE_INCLUDE_BASIN_SECTIONS = 32,
    AIM_SCENE_INCLUDE_SYMMETRY_PLANES = 64,
    AIM_SCENE_INCLUDE_LONE_PAIRS = 128,
    AIM_SCENE_CLASSIC_ALL      = 31,
    AIM_SCENE_ALL              = 95,
    AIM_SCENE_ALL_WITH_BASINS  = 63,
    AIM_SCENE_ALL_WITH_BASINS_AND_SYMMETRY = 127,
    AIM_SCENE_ALL_WITH_LONE_PAIRS = 223,
    AIM_SCENE_ALL_WITH_BASINS_AND_SYMMETRY_AND_LONE_PAIRS = 255
};

enum aim_scene_lone_pair_search_state {
    AIM_SCENE_LONE_PAIR_NOT_REQUESTED = 0,
    AIM_SCENE_LONE_PAIR_COMPLETED_FINITE_SEARCH = 1,
    AIM_SCENE_LONE_PAIR_PARTIAL = 2,
    AIM_SCENE_LONE_PAIR_UNSUPPORTED = 3,
    AIM_SCENE_LONE_PAIR_NOT_APPLICABLE = 4,
    AIM_SCENE_LONE_PAIR_FAILED = 5
};

enum aim_scene_line_kind {
    AIM_SCENE_LINE_BOND_PATH = 1,
    AIM_SCENE_LINE_GRAD_FLOW = 2,
    AIM_SCENE_LINE_CONTOUR   = 3
};

typedef struct aim_scene_cp {
    int32_t signature;
    int32_t rank;
    double  xyz[3];
    double  rho;
    char    label[24];
} aim_scene_cp;

typedef struct aim_scene_polyline {
    int32_t kind;       /* enum aim_scene_line_kind */
    int32_t atom_a;
    int32_t atom_b;
    int32_t n_pts;
    int32_t pt_offset;  /* offset in points into line_pts_xyz[total_line_pts * 3] */
    double  level_val;
} aim_scene_polyline;

typedef struct aim_scene_mesh {
    int32_t  atom_a;
    int32_t  atom_b;
    int32_t  bcp_index;
    int32_t  n_verts;
    int32_t  n_tris;
    double  *verts_xyz; /* [3 * n_verts] */
    int32_t *tris_idx;  /* [3 * n_tris] */
} aim_scene_mesh;

typedef struct aim_scene_basin_attractor {
    int32_t atom_index; /* matching nuclear attractor, or -1 for a nonnuclear attractor */
    double  xyz[3];
} aim_scene_basin_attractor;

typedef struct aim_scene_basin_section {
    char    label[40];
    double  origin[3];
    double  u[3];
    double  v[3];
    double  u_min;
    double  u_max;
    double  v_min;
    double  v_max;
    int32_t columns;
    int32_t rows;
    int32_t *owners; /* [columns * rows], v-major; -1 means that ascent did not resolve to a listed attractor */
} aim_scene_basin_section;

typedef struct aim_scene_symmetry_plane {
    int32_t operation_index;
    int32_t axial_family_representative;
    char    label[128];
    double  origin[3];
    double  normal[3];
    double  vertices_xyz[12]; /* four corners of the finite display quad */
} aim_scene_symmetry_plane;

typedef struct aim_scene_lone_pair_candidate {
    int32_t atom_index;          /* zero-based atom index whose density has the nonbonding candidate */
    double  xyz[3];              /* bohr */
    double  negative_laplacian;  /* electrons / bohr^5; local maximum of -Laplacian(rho), not pair population */
} aim_scene_lone_pair_candidate;

typedef struct aim_scene {
    char                title[128];
    double              bounds_min[3];
    double              bounds_max[3];
    int32_t             n_atoms;
    double             *atom_Z;
    double             *atom_xyz;       /* [3 * n_atoms] */
    int32_t             n_cps;
    aim_scene_cp       *cps;
    int32_t             n_lines;
    aim_scene_polyline *lines;
    int32_t             total_line_pts;
    double             *line_pts_xyz;   /* [3 * total_line_pts] */
    int32_t             n_meshes;
    aim_scene_mesh     *meshes;
    int32_t             eval_mode;      /* enum aim_df_mode (0=df_polish, 1=exact, 2=df_only) */
    int32_t                      n_basin_attractors;
    aim_scene_basin_attractor   *basin_attractors;
    int32_t                      n_basin_sections;
    aim_scene_basin_section     *basin_sections;
    int32_t                      symmetry_operations;
    char                         symmetry_group[16];
    int32_t                      n_symmetry_planes;
    aim_scene_symmetry_plane    *symmetry_planes;
    int32_t                          lone_pair_search_state; /* enum aim_scene_lone_pair_search_state */
    int32_t                          lone_pair_status;       /* raw enum aim_status; AIM_OK for complete/not-applicable */
    int32_t                          n_lone_pair_atoms_searched;
    int32_t                          n_lone_pair_candidates;
    aim_scene_lone_pair_candidate  *lone_pair_candidates;
} aim_scene;

AIM_API int32_t aim_scene_build(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const char *title_opt,
    uint32_t flags,
    aim_scene *out);

/* A scene from what a completed project stores (nuclei, critical points, traced bond paths), without evaluating its
 * density: for projects aim_scene_build cannot evaluate, such as four-component J0 projects. Only
 * AIM_SCENE_INCLUDE_CPS and AIM_SCENE_INCLUDE_BONDS are available; any other layer returns AIM_ERR_UNSUPPORTED, as does a
 * project without stored topology or bond paths. */
AIM_API int32_t aim_scene_build_stored(
    const char *h5_path,
    const char *title_opt,
    uint32_t flags,
    aim_scene *out);

AIM_API void aim_scene_free(aim_scene *sc);

AIM_API int32_t aim_scene_export_json(
    const aim_scene *sc,
    const char *out_path);

AIM_API int32_t aim_scene_export_web_js(
    const aim_scene *sc,
    const char *key_slug,
    int32_t append_mode,
    const char *out_path);

AIM_API int32_t aim_scene_export_svg(
    const aim_scene *sc,
    const char *out_path);

/* Emit binary ECMA-363 Universal 3D (.u3d) stream for interactive rotatable 3D-PDF via media9. */
AIM_API int32_t aim_scene_export_u3d(
    const aim_scene *sc,
    const char *out_path);

#ifdef __cplusplus
}
#endif

#endif /* AIM_SCENE_H */

/* include/aim/crystal.h */
/*
 * aim/crystal.h — Periodic Bloch crystals, automatic k-mesh selector & torus topology
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_CRYSTAL_H
#define AIM_CRYSTAL_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 9. Periodic Solids (Automatic k-Point Selection, Built-In Models, & Crystal Zero-Flux)
 * ------------------------------------------------------------------------- */
/* Automatic symmetry-preserving Gamma-centered k-grid selector (CONVENTIONS.md Section 5.3):
 * Given primitive lattice vectors lattice_vectors[9] (row-major [a1; a2; a3] in bohr; zero row = non-periodic)
 * and atomic coordinates atom_xyz[3 * n_atoms], infers periodicity d in {0,1,2,3} (detecting vacuum
 * slab/wire gaps > 12 bohr) and chooses point-group-preserving Gamma-centered counts nk_out3[3]
 * for cutoff length R_k (30 bohr when is_metallic == 0; 50 bohr when is_metallic != 0). */
AIM_API int32_t aim_select_kgrid_auto(
    int32_t n_atoms,
    const double *atom_xyz,
    const double *lattice_vectors,
    int32_t is_metallic,
    int32_t *dim_periodic_out,
    int32_t *nk_out3);

/* Self-consistent Monkhorst-Pack Bloch crystal constructors (pass nk_mp = AIM_KGRID_AUTO = 0
 * for automatic symmetry-preserving Gamma-centered R_k + gap-adaptive metallic refinement!):
 *   - BCC Li (Im-3m, space group 229, a_bohr ~ 6.597): 14-face Wigner-Seitz cell with <EDF> 1s^2 core;
 *   - Rock-Salt LiH (Fm-3m, space group 225, a_bohr ~ 7.716): Li(4a) + H(4b) ionic crystal.
 * a_bohr is used as given. Returns NULL for an a_bohr that is not a positive finite number, or when the lattice
 * sums of the model would be truncated: when a lattice vector within 22 bohr lies outside |i|, |j|, |k| <= 5 of the
 * primitive vectors, or when more than 512 images lie within 22 bohr (a_bohr <= 5.728312 for BCC Li,
 * a_bohr <= 7.137742 for rock-salt LiH). */
AIM_API aim_crystal *aim_crystal_create_bcc_li(double a_bohr, int32_t nk_mp);
AIM_API aim_crystal *aim_crystal_create_rocksalt_lih(double a_bohr, int32_t nk_mp);

/* Built-in crystal model from geometry: given n_atoms, nuclear_charges, atom_xyz and primitive lattice vectors
 * lattice_vectors[9], returns BCC Li for one atom and rock-salt LiH otherwise on the automatic k grid, with
 * a_bohr = cbrt(2 V) or cbrt(4 V) from the cell volume V, and NULL for zero volume or unsupported cell sizes. */
AIM_API aim_crystal *aim_crystal_model_from_geometry(
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    const double *lattice_vectors);

AIM_API int32_t aim_crystal_kgrid_info(
    const aim_crystal *crystalystal,
    int32_t *dim_periodic_out,
    int32_t *nk_xyz_out3,
    int32_t *n_kpts_total_out,
    double *band_gap_ha_out,
    int32_t *is_metallic_out);

AIM_API void           aim_crystal_destroy(aim_crystal *crystal);

AIM_API int32_t aim_crystal_eval_density_batch(
    aim_ctx *ctx,
    const aim_crystal *crystalystal,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *lap_out);

/* Verify zero-flux nabla(rho) . n == 0 across crystallographic Wigner-Seitz / mirror faces
 * using adaptive 2D Gauss-Kronrod quadrature: writes max |nabla(rho) . n| on {111} and {100} faces
 * into face_flux_out2[2]. */
AIM_API int32_t aim_crystal_verify_ws_zero_flux(
    const aim_crystal *crystalystal,
    double *face_flux_out2);

/* Classify torus critical points per primitive cell and verify chi(T^3) = n - b + r - c == 0:
 * writes counts_nbrc_out[4] = {n, b, r, c} and *euler_torus_out = n - b + r - c. The sites and multiplicities are
 * those of a cubic density. They are used only where the cubic group maps the lattice, every atom (modulo the lattice)
 * and the set of k points with its weights and band occupations onto themselves, in a cell whose lattice sums are
 * not cut short (the constructors refuse those); otherwise AIM_ERR_UNSUPPORTED, with nothing written, as for a
 * rock-salt cell with an even number of grid points per axis, or a metal whose band occupations at a k point and at
 * its images differ by more than 1e-9 (an odd automatic grid does not rule that out). */
AIM_API int32_t aim_crystal_torus_topology(
    const aim_crystal *crystalystal,
    int32_t *counts_nbrc_out4,
    int32_t *euler_torus_out);

/* Integrate primitive-cell atomic basins adaptively in either AIM_SYM_MAXIMAL (certified orbit &
 * irreducible site-wedge projection) or explicit AIM_SYM_C1, reporting honest N(Omega), q, G, K, L:
 * out_atoms_flat[n_basis_atoms * 8] = {Z, N, q, volume, G, K, L, r_bcp_along_bond}
 * summary_out[3] = {N_sum - N_cell_exact, sum_L, max_abs_L}. AIM_SYM_MAXIMAL uses the symmetry wedge
 * only where the cubic group passes aim_crystal_torus_topology; otherwise it falls back to AIM_SYM_C1
 * and sets r_bcp_along_bond to NaN in both modes. */
AIM_API int32_t aim_crystal_integrate_cell_flat(
    aim_ctx *ctx,
    const aim_crystal *crystalystal,
    int32_t sym_mode,
    double *out_atoms_flat,
    double *summary_out3);

#ifdef __cplusplus
}
#endif

#endif /* AIM_CRYSTAL_H */

/* include/aim/ga_lchem.h */
/*
 * aim/ga_lchem.h — G_{4,4,0} Schwinger-Bader algebra, sector plugins, 15-rung L_chem & MC-AIM
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GA_LCHEM_H
#define AIM_GA_LCHEM_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 10. G_{4+M_F,4+M_F,0|M_B,M_B} Schwinger-Bader Core, Dyadic <-> Witt
 *     Isomorphism, Auto-Telescoping Compton Horizon, & Sector Plugins
 * ------------------------------------------------------------------------- */
#define AIM_GA44_DIM       256
#define AIM_PLUGIN_ABI_V1  1u

/* Explicitly tagged 2-body XC / cumulant tiers (CONVENTIONS.md Section 6, Principle 5) */
enum aim_xc_tier {
    AIM_XC_NONE          = 0, /* Hartree only / 1e exact */
    AIM_XC_EXACT_2RDM    = 1, /* Exact inactive + active 2-RDM cumulant (KS/KR-SA-GASSCF, FCI) */
    AIM_XC_LOWRANK_MODES = 2, /* Low-rank Cholesky / DF / natural-geminal modes + honest residual */
    AIM_XC_KS_DFT        = 3, /* Semilocal/hybrid Kohn-Sham DFT adapter (never conflated with 2-RDM) */
    AIM_XC_HF_EXCHANGE   = 4, /* Single-determinant RHF/ROHF/UHF Fock exchange cumulant */
    AIM_XC_UNAVAILABLE   = 5  /* The data do not determine the pair density: BIE requests return AIM_ERR_UNSUPPORTED */
};

/* Auto-telescoping Schwinger-Bader horizon selector (lambda_C = 0 on L_BO; 1/c on L_chem) */
enum aim_horizon_mode {
    AIM_HORIZON_AUTO    = 0,
    AIM_HORIZON_SHARP   = 1, /* Heaviside zero-flux basin (lambda_C = 0) */
    AIM_HORIZON_COMPTON = 2  /* Furry Compton POVM + Erf-Maxwell (lambda_C = 1/c) */
};

/* Sector plugin capability flags */
enum aim_plugin_caps {
    AIM_PCAP_WITT_1RDM      = (1u << 0),
    AIM_PCAP_EXACT_2RDM     = (1u << 1),
    AIM_PCAP_LOWRANK_MODES  = (1u << 2),
    AIM_PCAP_KS_DFT         = (1u << 3),
    AIM_PCAP_RELATIVISTIC   = (1u << 4),
    AIM_PCAP_NONBO_WEYL     = (1u << 5),
    AIM_PCAP_PERIODIC_BLOCH = (1u << 6)
};

/* Fixed 256-blade West-Coast G_{4,4,0} multivector (+1,-1,-1,-1, +1,-1, +1,+1):
 * bitmask b in 0..255 represents canonical ordered wedge product of g_0 .. g_7. */
typedef struct aim_mv44 {
    double c[AIM_GA44_DIM];
} aim_mv44;

typedef struct aim_plugin_dso aim_plugin_dso;

/* Polynomial-scaling osp(2 M_F | 2 M_B) -> G_{4,4,0} sector plugin vtable */
typedef struct aim_sector_plugin {
    uint32_t    abi_version;        /* AIM_PLUGIN_ABI_V1 */
    const char *name;               /* e.g. "dirac_4c_krgas", "pyscf_manybody", "cp2k_quickstep" */
    int32_t     m_fermi;            /* M_F fermionic Witt pairs in G_{M_F, M_F, 0} */
    int32_t     m_bose;             /* M_B bosonic Weyl pairs in W_{M_B, M_B} */
    int32_t     xc_tier;            /* enum aim_xc_tier */
    int32_t     horizon_mode;       /* enum aim_horizon_mode */
    uint32_t    capabilities;       /* bitwise OR of enum aim_plugin_caps */
    double      xc_trunc_residual;  /* raw unforced cumulant trace residual for LOWRANK_MODES */
    void       *provider_ctx;

    /* Project osp(2 M_F | 2 M_B) state into a aim_wfn* handle (1-RDM + tagged cumulant + <EDF>) */
    int32_t   (*build_wfn)(void *pctx, aim_ctx *ctx, aim_wfn **wfn_out);

    /* Optional provider-supplied body-frame scalar/current jet. Its field definition and status
     * belong to the provider; this callback alone does not define an all-particle MC-AIM Gamma
     * or connect the field to AIM critical-point/basin analysis. */
    int32_t   (*eval_osmotic_ga44)(
        void *pctx,
        aim_int n_pts,
        const double *xyz_pts,
        double *gamma_osm_out,
        double *grad_gamma_out,
        aim_mv44 *mv_current_out);

    /* Optional symplectic Weyl W_{M_B, M_B} bosonic nuclear/phonon/cavity moments {occ, <q>, <p>} */
    int32_t   (*fetch_weyl_moments)(void *pctx, int32_t *n_modes_out, double *moments_out3);

    void      (*destroy)(void *pctx);
} aim_sector_plugin;

typedef int32_t (*aim_plugin_init_fn)(aim_sector_plugin *out_plugin);

/* West-Coast G_{4,4,0} multivector algebra (+1,-1,-1,-1, +1,-1, +1,+1) */
AIM_API int32_t aim_ga44_metric_sig(int32_t *sig_out8);
AIM_API void    aim_mv44_zero(aim_mv44 *out);
AIM_API void    aim_mv44_scalar(double s, aim_mv44 *out);
AIM_API int32_t aim_mv44_blade(uint32_t mask, double coeff, aim_mv44 *out);
AIM_API int32_t aim_mv44_gp(const aim_mv44 *A, const aim_mv44 *B, aim_mv44 *out);
AIM_API int32_t aim_mv44_wedge(const aim_mv44 *A, const aim_mv44 *B, aim_mv44 *out);
AIM_API int32_t aim_mv44_lcontract(const aim_mv44 *A, const aim_mv44 *B, aim_mv44 *out);
AIM_API int32_t aim_mv44_reverse(const aim_mv44 *A, aim_mv44 *out);
AIM_API int32_t aim_mv44_commutator(const aim_mv44 *A, const aim_mv44 *B, aim_mv44 *out);

/* Conformal G_{1,1,0} null Witt pair (e_o, e_inf) & Bader virial bivector D_vir = e_o ^ e_inf */
AIM_API int32_t aim_mv44_null_conformal(
    aim_mv44 *eo_out,
    aim_mv44 *einf_out,
    aim_mv44 *dvir_out);

/* Bijective Isomorphism: 3x3 Gibbs Dyadic M[9] <-> G_{3,3,0}^+ Grade-2 Witt Bivector B_M in G_{4,4,0}
 *   B_M = 0.5 * sum_{i,j=1}^3 M_{ij} (w_i ^ w^j),  [B_A, B_B] == B_{[A, B]},  Tr(M) recovered exactly. */
AIM_API int32_t aim_dyadic3x3_to_witt44(const double *M9, aim_mv44 *B_out);
AIM_API int32_t aim_witt44_to_dyadic3x3(const aim_mv44 *B_in, double *M9_out, double *trace_out);

/* Faraday bivector F = E + c I_4 B and Maxwell observables from -F v F/(8 pi).
 * T_dyadic9_out is the row-major traction stress sigma_ij. With metric (+---)
 * and x^0 = c t, the outward field momentum flux is T_EM^ij = -sigma_ij. */
AIM_API int32_t aim_maxwell_faraday_stress44(
    const double *E3,
    const double *B3,
    double c_au,
    aim_mv44 *F_out,
    double *lagrangian_em_out,
    double *energy_dens_out,
    double *poynting3_out,
    double *T_dyadic9_out);

/* Origin-covariant charged-basin dipole D_A = d_raw + Q_A e_o under rotor T_{-Y0} = 1 + 0.5 Y0 ^ e_inf */
AIM_API int32_t aim_covariant_dipole44(
    const double *d_raw3,
    double Q_net,
    const double *shift_Y3,
    aim_mv44 *D_orig_out,
    aim_mv44 *D_shifted_out,
    double *d_shifted3_out);

/* Madelung-Takabayasi-Hestenes 4c polar spinor decomposition in G_{1,3,0}^+ (zero _Complex):
 * returns the electron-sector density Gamma_e = J^0 = |psi_L|^2 + |psi_S|^2 >= 0. It may vanish
 * at nodes and is not the mass-weighted all-particle MC-AIM field. */
AIM_API int32_t aim_dirac_polar_mth(
    const double *spinor_even8,
    double *gamma_osm_out,
    double *sigma_bar_out,
    double *omega_ps_out,
    double *rho0_out,
    double *beta_yt_out,
    double *current4_out,
    double *rotor_even8_out);

/* Auto-telescoping Compton Erf-Maxwell kernel & Furry POVM skin (lambda_C = 0 -> sharp L_BO Bader) */
AIM_API double  aim_resolve_horizon_lambda_c(int32_t horizon_mode, uint32_t plugin_caps, double c_au);
AIM_API int32_t aim_compton_erf_coulomb(double r, double lambda_c, double *phi_out, double *e_rad_out);
AIM_API double  aim_compton_povm_weight(double s_signed, double mean_curv_H, double lambda_c);

/* Tagged XC metadata & dual static/DSO sector-plugin loaders (dlopen / LoadLibraryA) */
AIM_API int32_t aim_wfn_set_xc_metadata(aim_wfn *wfn, int32_t xc_tier, double trunc_residual, double lambda_c);
AIM_API int32_t aim_wfn_xc_info(const aim_wfn *wfn, int32_t *xc_tier_out, double *trunc_residual_out, double *lambda_c_out);
AIM_API aim_wfn *aim_wfn_from_sector_plugin(aim_ctx *ctx, const aim_sector_plugin *plugin, int32_t *status_out);
AIM_API aim_plugin_dso *aim_plugin_load_dso(const char *dso_path, const char *init_symbol, aim_sector_plugin *plugin_out, int32_t *status_out);
AIM_API void    aim_plugin_unload_dso(aim_plugin_dso *dso, aim_sector_plugin *plugin_inout);

/* -------------------------------------------------------------------------
 * 10. 15-Rung L_chem Model for H2+ & HD+
 * ------------------------------------------------------------------------- */
enum aim_lchem_rung_flags {
    AIM_LCHEM_BO_ONLY     = 0u,
    AIM_LCHEM_E_PAR       = (1u << 0),
    AIM_LCHEM_E_PERP      = (1u << 1),
    AIM_LCHEM_B_STATIC    = (1u << 2),
    AIM_LCHEM_E_OMEGA     = (1u << 3),
    AIM_LCHEM_MASS_DBOC   = (1u << 4),
    AIM_LCHEM_NUCLEI_3B   = (1u << 5),
    AIM_LCHEM_FINITE_SIZE = (1u << 6),
    AIM_LCHEM_DIRAC       = (1u << 7),
    AIM_LCHEM_DIRAC_B     = (1u << 8),
    AIM_LCHEM_MOMENTS     = (1u << 9),
    AIM_LCHEM_ROT_MAG     = (1u << 10),
    AIM_LCHEM_DIRAC_NUC   = (1u << 11),
    AIM_LCHEM_MIXED_OPT   = (1u << 12),
    AIM_LCHEM_CAVITY      = (1u << 13),
    AIM_LCHEM_QED_LAMB    = (1u << 14),
    AIM_LCHEM_ALL_MAX     = 0x7FFFu
};

typedef struct aim_h2p_lchem_params {
    int32_t  is_hd_plus;     /* 0 = H2+, 1 = HD+ */
    uint32_t rung_flags;     /* bitmask of enum aim_lchem_rung_flags */
    int32_t  J_rot;          /* rotational angular momentum J >= 0 */
    double   R_bohr;         /* internuclear distance R > 0.15; QED flag requires R <= 7 bohr */
    double   F_z_au;         /* static axial electric field */
    double   F_x_au;         /* static transverse electric field */
    double   B_z_au;         /* static axial magnetic induction */
    double   omega_au;       /* optical driving frequency */
    double   gamma_damp_au;  /* resonant Lorentzian damping */
    double   lambda_cav_au;  /* Pauli-Fierz cavity coupling strength */
    double   omega_cav_au;   /* quantized cavity mode frequency */
    double   c_au;           /* speed of light (<= 0 uses AIM_C_AU) */
} aim_h2p_lchem_params;

typedef struct aim_h2p_lchem_result {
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
    double E_BIE_atom1;
    double E_BIE_atom2;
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
} aim_h2p_lchem_result;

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
 *  - E_BIE_atom1/2: whenever a requested term has no basin partition (transverse field, B^2 diamagnetic,
 *    DBOC, mass-velocity, recoil, rotation, cavity). Otherwise they are the one-electron BIE energies plus
 *    each nucleus' contact terms, and their sum is not forced onto E_total_max.
 * The B-field g-shift anisotropy (DIRAC_B), the rotational g factor (ROT_MAG) and the recoil expression
 * (DIRAC_NUC) contain coefficients with no cited derivation; aim_h2p_lchem_diag.empirical_flags marks them. */
typedef struct aim_h2p_lchem_diag {
    double   N_residual;        /* N_atom1 + N_atom2 - 1, as computed */
    double   N_error_estimate;  /* embedded error estimate of the surface-direction quadrature */
    double   E_el_atom1;        /* one-electron BIE energy of the density (NaN if F_x != 0) */
    double   E_el_atom2;
    double   E_el_residual;     /* E_el_atom1 + E_el_atom2 - (E_BO - alpha_par F_z^2 / 2); O(F_z^4) */
    double   E_BIE_residual;    /* E_BIE_atom1 + E_BIE_atom2 - E_total_max */
    double   surface_eta_end;   /* eta of the surface at large xi */
    double   surface_xi_frozen; /* beyond this xi (negligible density) eta is held constant */
    uint32_t unsupported_flags; /* requested rungs with outputs returned as NaN */
    uint32_t empirical_flags;   /* requested rungs whose values contain uncited coefficients */
} aim_h2p_lchem_diag;

AIM_API int32_t aim_h2p_lchem_max_diag(
    const aim_h2p_lchem_params *params,
    aim_h2p_lchem_result *out_res,
    aim_h2p_lchem_diag *diag_out /* may be NULL */);

/* diag_flat10: the members of aim_h2p_lchem_diag in order */
AIM_API int32_t aim_h2p_lchem_max_diag_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *model_params9,
    double *diag_flat10);

AIM_API int32_t aim_h2p_lchem_max(
    const aim_h2p_lchem_params *params,
    aim_h2p_lchem_result *out_res);

AIM_API int32_t aim_h2p_lchem_max_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *model_params9,
    double *result_flat30);

/* =========================================================================
 * Multicomponent Non-Born-Oppenheimer (MC-AIM) Prototype (<Non-BO Quantum Species>)
 * =========================================================================
 * Implements Gamma_MC(r) = sum_s (m_e / m_s) rho_s^(1)(r) >= 0 (the Gamma density and its inverse-mass weights are those of
 * the multicomponent theory of Goli and Shahbazian) with explicit species
 * metadata, exchange statistics, mass factors, input RDM normalization, and per-species
 * kinetic/basin results kept strictly distinct from aim_atom_result. Densities are used as
 * supplied. Borrowed electronic wavefunctions retain their orbital occupations in either convention.
 * Note: "gamma_MC" carries AIM_TIER_RED (best-case GREEN) in the First Principles
 * selector registry (aim_selector_find("gamma_MC")), reported on every result.
 */
#define AIM_MC_MAX_SPECIES 16

enum aim_mc_stats {
    AIM_MC_FERMION         = 1,
    AIM_MC_BOSON           = 2,
    AIM_MC_DISTINGUISHABLE = 3
};

enum aim_mc_rdm_norm {
    AIM_MC_NORM_PARTICLE_COUNTING = 1,
    AIM_MC_NORM_UNIT              = 2
};

/* What the electron slot of a state holds. It decides which field the state partitions:
 *   RHO          the nonrelativistic (or Levy-Leblond) number density: the field is Gamma_MC = sum_s (m_e/m_s) rho_s;
 *   J0           J_e^0 = psi^dagger psi of the Dirac picture, large and small components: the field is
 *                Gamma_MC^rel = sum_s (m_e/m_s) J_s^0, which with nonrelativistic quantum nuclei is
 *                J_e^0 + sum_s (m_e/m_s) rho_s, reduces to J_e^0 for one species and to Gamma_MC for c -> infinity;
 *   2C_PICTURE   the density of an effective two-component picture (X2C): not J^0, never labelled gamma_mc_rel;
 *   UNSPECIFIED  a callback source whose picture the caller did not declare (aim_mc_state_set_electron_field).
 * Gamma_MC^rel puts J_s^0 in the place of rho_s of the Gamma density of Goli and Shahbazian. It was adopted on 2026-12-23 and
 * carries the registry status of gamma_MC (aim_selector_find("gamma_mc_rel"): RED, verdict open): a basin result of it is a
 * diagnostic. */
enum aim_mc_electron_field {
    AIM_MC_ELECTRON_FIELD_UNSPECIFIED = 0,
    AIM_MC_ELECTRON_FIELD_RHO         = 1,
    AIM_MC_ELECTRON_FIELD_J0          = 2,
    AIM_MC_ELECTRON_FIELD_2C_PICTURE  = 3
};

typedef struct aim_mc_state aim_mc_state;

typedef struct aim_mc_state_info {
    char    coordinate_frame[64];
    int32_t rdm_norm;             /* enum aim_mc_rdm_norm */
    int32_t selector_tier;        /* AIM_TIER_RED from aim_selector_find("gamma_MC") */
    int32_t has_electrons;
    int32_t n_quantum_species;    /* non-electronic quantum species count */
    int32_t total_species;        /* (has_electrons ? 1 : 0) + n_quantum_species */
    double  n_electrons;
    double  tr_gamma_mc;          /* analytic sum_s (m_e / m_s) tr_s */
    int32_t electron_field;       /* enum aim_mc_electron_field */
    char    field_label[32];      /* the field the state partitions: "gamma_mc_rel", "gamma_mc_2c_picture" or "gamma_mc" */
} aim_mc_state_info;

typedef struct aim_mc_species_info {
    char    symbol[32];
    double  mass_me;              /* M_s / m_e > 0 */
    double  charge;               /* Z_s */
    double  spin;                 /* I_s >= 0 */
    int32_t statistics;           /* enum aim_mc_stats */
    int32_t is_callback;          /* 1 when supplied via aim_density_source callback, 0 for GTO */
    int32_t n_prims;
    int32_t n_orb;
    double  n_particles;
    double  tr_rdm1;              /* GTO overlap trace, or declared callback trace (N_s for counting, 1 for a populated unit-normalized species) */
    int32_t has_ea_2rdm;
    int32_t ea_n_e_orb;
    int32_t ea_n_sp_orb;
    double  tr_ea_2rdm;           /* analytic trace when electron-species pair 2-RDM is attached */
} aim_mc_species_info;

typedef struct aim_mc_species_basin {
    char    symbol[32];
    double  mass_weight;          /* m_e / m_s */
    double  N_s;                  /* raw int_{Omega} rho_s^(1)(r) d^3r (never rescaled) */
    double  Gamma_N_s;            /* (m_e / m_s) * N_s contribution to Gamma_N */
    double  G_s;                  /* int_{Omega} G_s(r) d^3r (NAN if no kinetic callback) */
    double  K_s;                  /* int_{Omega} K_s(r) d^3r (NAN if no kinetic callback) */
    double  L_s;                  /* K_s - G_s = -(1/(4 m_s)) int_{Omega} Delta rho_s^(1) d^3r */
} aim_mc_species_basin;

typedef struct aim_mc_basin_result {
    int32_t attractor_index;
    int32_t atom_index;
    int32_t converged;
    int32_t selector_tier;        /* AIM_TIER_RED */
    double  attractor_xyz[3];
    double  Gamma_N;              /* raw int_{Omega} Gamma_MC(r) d^3r */
    double  volume;               /* int_{Omega, rho>=cutoff} d^3r */
    double  G_mc;                 /* sum_s G_s */
    double  K_mc;                 /* sum_s K_s */
    double  L_mc;                 /* K_mc - G_mc */
    double  component_sum_N_diff; /* (sum_s Gamma_N_s) - Gamma_N; independent cubatures leave a finite tolerance-level residual */
    /* AIM_MC_DIAG_SMALL_COMPONENT_FLUX, four-component electrons only (NaN when not requested). rho_S = psi_S^dagger psi_S is the
     * density of the small components, J^0 = psi^dagger psi = rho_L + rho_S the selector density, and psibar psi = rho_L - rho_S
     * the scalar density, which is never a selector. The amplitude boundary term of the second-order Dirac action, on a surface
     * with outward normal n, is -(eps/2) sum_s m_s^-1 d_n(psibar psi)_s. On the zero-flux surface of Gamma_MC^rel = sum_s
     * (m_e/m_s) J_s^0, where sum_s m_s^-1 d_n J^0_s vanishes and J^0 = psibar psi + 2 rho_S, it equals
     * +eps sum_s m_s^-1 d_n rho_S,s: the boundary term that the zero-flux surface of the J^0 selector leaves in the
     * second-order representative, a property of that representative and not of K3 (it is absent for the slice representative
     * L_J that K3 names; CONVENTIONS.md section 6 item 6). It is reported, never
     * subtracted from the field and never rescaled. The nonrelativistic nuclei have rho_S = 0, so only the electron term
     * m_e^-1 d_n rho_S,e remains; the nuclei of the relativistic NEO-FCI are Dirac particles and add their own terms
     * m_s^-1 d_n rho_S,s. Atomic units; the three numbers below are the eps = 1 moment over the whole closed boundary
     * of a basin, computed through the divergence theorem on the sampled basin. */
    double  small_component_N;             /* int_Omega rho_S d^3r: the small-component population of the basin, summed over the species (the
                                              electrons', and those of the quantum species that are Dirac particles) */
    double  small_component_boundary_flux; /* oint_{dOmega} sum_s m_s^-1 d_n rho_S,s dS = int_Omega sum_s m_s^-1 Laplacian rho_S,s d^3r.
                                              A basin with several interatomic surfaces is not decomposed over them, and a defect
                                              that changes sign on a surface can integrate to zero while it does not vanish */
    double  total_field_boundary_flux;     /* oint_{dOmega} d_n Gamma dS = int_Omega Laplacian Gamma d^3r, zero for an exact
                                              zero-flux basin: a control of the partition of the whole field. It carries the cubature
                                              floor of the Laplacian of the whole field (about 1e-7 per basin for two electrons, the
                                              same for a Levy-Leblond state), which is not the error of the two numbers above, whose
                                              integrands are smaller by about N_S / N_e */
    int32_t n_species;
    aim_mc_species_basin species[AIM_MC_MAX_SPECIES];
} aim_mc_basin_result;

typedef struct aim_mc_report {
    int32_t selector_tier;        /* AIM_TIER_RED (the registry tier of the field named in field_label) */
    int32_t electron_field;       /* enum aim_mc_electron_field */
    char    field_label[32];      /* "gamma_mc_rel", "gamma_mc_2c_picture" or "gamma_mc" */
    int32_t n_basins;
    int32_t n_unconverged_basins;
    int32_t n_species;
    int32_t n_sample_points;
    uint32_t diagnostics;         /* the diagnostics that were computed: AIM_MC_DIAG_* bits */
    double  sum_small_component_N;             /* sum over the basins of small_component_N: the small-component population of the
                                                  state (NaN when not computed) */
    double  sum_small_component_boundary_flux; /* sum over the basins of small_component_boundary_flux: zero in exact arithmetic,
                                                  since each interface enters twice with opposite normals, so its size is the
                                                  quadrature error of the total; misassignment between two basins cancels in it
                                                  (NaN when not computed) */
    double  sum_total_field_boundary_flux;     /* the same sum of total_field_boundary_flux (NaN when not computed) */
    double  sum_Gamma_N;
    double  ref_Gamma_N;
    double  closure_residual_Gamma_N;
    double  sum_N_species[AIM_MC_MAX_SPECIES];
    double  ref_N_species[AIM_MC_MAX_SPECIES];
    double  sum_L_species[AIM_MC_MAX_SPECIES];
    double  sum_L_mc;
    aim_density_basins_report bk_report;
} aim_mc_report;

AIM_API aim_mc_state *aim_mc_state_create(
    const char *coordinate_frame,
    int32_t rdm_norm,
    int32_t *status_out);

/* Parse a .wfx file / memory buffer containing optional electronic orbitals and
 * <Non-BO Quantum Species> ... </Non-BO Quantum Species>. */
AIM_API aim_mc_state *aim_mc_state_load_file(
    const char *wfx_path,
    int32_t *status_out);

AIM_API aim_mc_state *aim_mc_state_load_buffer(
    const char *buf,
    size_t len,
    int32_t *status_out);

AIM_API void aim_mc_state_destroy(aim_mc_state *mc);

/* Attach an external borrowed electronic aim_wfn* (caller keeps ownership and must outlive mc),
 * or an arbitrary density/kinetic callback source (including 4-component aim_wfx_4c_density). */
AIM_API int32_t aim_mc_state_attach_electrons_wfn(
    aim_mc_state *mc,
    const aim_wfn *wfn_borrowed);

AIM_API int32_t aim_mc_state_attach_electrons_source(
    aim_mc_state *mc,
    const aim_density_source *source,
    aim_kinetic_eval_fn kinetic_eval,
    void *kinetic_user,
    aim_int kinetic_n_scratch,
    double n_electrons);

/* Diagnostics of aim_mc_integrate_basins, off by default because they add a pass over the sample points.
 * AIM_MC_DIAG_SMALL_COMPONENT_FLUX requests small_component_N, small_component_boundary_flux and total_field_boundary_flux
 * of aim_mc_basin_result, for a state whose electron slot is a four-component density with small-component functions. */
#define AIM_MC_DIAG_SMALL_COMPONENT_FLUX 1u

/* Attach the four-component electrons of a loaded state (aim_wfx_4c_density_load_* ): the electron slot then holds
 * J_e^0 = psi^dagger psi, large and small components, with the local Dirac kinetic density when the state has small
 * components. The caller keeps ownership and must keep the density alive as long as mc. The field is J0 for a four-component
 * Hamiltonian (4C-DC, 4C-DCG, 4C-DCB) with small components, and 2C_PICTURE for a state without them.
 * AIM_ERR_UNSUPPORTED when the state is a response density or holds fewer electrons than it declares. */
AIM_API int32_t aim_mc_state_attach_electrons_4c(aim_mc_state *mc, const aim_wfx_4c_density *density);

/* Declare the picture of the electron slot of a callback source or of a wavefunction that holds a density other than the
 * nonrelativistic one (enum aim_mc_electron_field): the relativistic NEO-FCI declares the J^0 marginal of its Dirac spinors this
 * way where its small components are zero (c >= 1e7); otherwise the electron slot of that state is a four-component density that
 * the state owns (the natural spinors of the electron one-matrix), which declares its own picture. AIM_ERR_ARG for a value that
 * is not one of the four, AIM_ERR_UNSUPPORTED when the slot holds a four-component state, or no electrons. */
AIM_API int32_t aim_mc_state_set_electron_field(aim_mc_state *mc, int32_t field);

/* Request diagnostics (AIM_MC_DIAG_* bits; 0 clears them) for the following aim_mc_integrate_basins. AIM_ERR_ARG for an
 * unknown bit, AIM_ERR_UNSUPPORTED when AIM_MC_DIAG_SMALL_COMPONENT_FLUX is requested and the electron slot is not a
 * four-component density with small-component functions (a scalar, Levy-Leblond or two-component-picture electron state has no
 * rho_S). Attaching another electron source clears the request. */
AIM_API int32_t aim_mc_state_set_diagnostics(aim_mc_state *mc, uint32_t flags);

/* Drop every quantum species and keep the electron slot: the state then partitions the electron field alone (J_e^0 for
 * four-component electrons, rho_e for a scalar wavefunction). The comparison of that partition with the one of the
 * whole state is the one-species limit of the adopted field. */
AIM_API int32_t aim_mc_state_remove_species(aim_mc_state *mc);

/* Add a quantum nuclear / exotic species in Cartesian GTO basis with natural-orbital (occ, mo_C)
 * OR full primitive-basis symmetric 1-RDM (gamma_prim [n_prims * n_prims]). One of {mo_occ/mo_C, gamma_prim}
 * must be non-NULL; both are NOT supplied simultaneously. */
AIM_API int32_t aim_mc_state_add_species_gto(
    aim_mc_state *mc,
    const char *symbol,
    double mass_me,
    double charge,
    double spin,
    int32_t statistics,
    double n_particles,
    int32_t n_prims,
    const double *center_xyz,     /* [3 * n_prims] */
    const int32_t *prim_type,     /* [n_prims], Keith 1..84 */
    const double *prim_exp,       /* [n_prims], > 0 */
    int32_t n_orb,                /* 0 when using gamma_prim directly */
    const double *mo_occ,         /* [n_orb], nullable */
    const double *mo_C,           /* [n_orb * n_prims], nullable */
    const double *gamma_prim);    /* [n_prims * n_prims], nullable */

/* Add an arbitrary quantum species backed by a user aim_density_source + optional kinetic callback. */
AIM_API int32_t aim_mc_state_add_species_source(
    aim_mc_state *mc,
    const char *symbol,
    double mass_me,
    double charge,
    double spin,
    int32_t statistics,
    double n_particles,
    const aim_density_source *source,
    aim_kinetic_eval_fn kinetic_eval,
    void *kinetic_user,
    aim_int kinetic_n_scratch);

/* Attach a real mixed electron-species pair tensor in canonical axis order
 * Gamma[i_e, a_s, j_e, b_s], flattened row-major as [i_e, a_s, j_e, b_s].
 * Both species must have explicit, fixed integer particle counts and the state
 * must use PARTICLE_COUNTING normalization. The tensor's orbital axes must be
 * the orthonormal MO order of the attached electronic aim_wfn and the selected
 * GTO species' MO arrays (n_e_orb == wfn orbital count; n_sp_orb == species
 * MO count). Active-space-only axes are not accepted. The setter checks pair
 * Hermiticity, Tr(Gamma) == N_e N_s, and
 * sum_a Gamma[i,a,j,a] == N_s gamma_e[i,j] and
 * sum_i Gamma[i,a,i,b] == N_e gamma_s[a,b]. It returns AIM_ERR_UNSUPPORTED
 * when those basis or normalization conditions cannot be verified.
 * These algebraic checks cannot establish state provenance: callers must bind
 * the pair tensor and both 1-RDMs to the same selected state. The legacy MC
 * record has no explicit state or basis IDs. quantum_species_idx is zero-based
 * among non-electronic quantum species. */
AIM_API int32_t aim_mc_state_set_species_ea_2rdm(
    aim_mc_state *mc,
    int32_t quantum_species_idx,
    int32_t n_e_orb,
    int32_t n_sp_orb,
    const double *gamma_ea);

/* Attach a real species-species pair tensor of the quantum species a < b (zero-based among the non-electronic species) in canonical
 * axis order Gamma[a1, b1, a2, b2], flattened row-major, in the natural orbitals of both species: the ordered particle-counting
 * density <a+_{a1} a+_{b1} a_{b2} a_{a2}>. Both species must be Gaussian species with fixed integer particle counts and the state
 * must use PARTICLE_COUNTING normalization. The setter checks Hermiticity, Tr(Gamma) == N_a N_b and the two contractions
 * sum_b Gamma[a1,b,a2,b] == N_b gamma_a[a1,a2] and sum_a Gamma[a,b1,a,b2] == N_a gamma_b[b1,b2], and returns AIM_ERR_UNSUPPORTED when
 * they fail. These checks cannot establish state provenance (see aim_mc_state_set_species_ea_2rdm). A tensor that is not
 * attached is never replaced by a product of the 1-RDMs. */
AIM_API int32_t aim_mc_state_set_species_pair_2rdm(
    aim_mc_state *mc,
    int32_t quantum_species_a,
    int32_t quantum_species_b,
    int32_t n_a_orb,
    int32_t n_b_orb,
    const double *gamma_ab);

/* Copy an attached species-species pair tensor. With gamma_ab_out == NULL and capacity == 0 the orbital counts and the
 * extent *n_values_out are queried. AIM_ERR_UNSUPPORTED when the pair has no tensor; a short buffer returns AIM_ERR_RANGE and
 * copies nothing. */
AIM_API int32_t aim_mc_state_get_species_pair_2rdm(
    const aim_mc_state *mc,
    int32_t quantum_species_a,
    int32_t quantum_species_b,
    int32_t *n_a_orb_out,
    int32_t *n_b_orb_out,
    size_t capacity,
    double *gamma_ab_out,
    size_t *n_values_out);

/* Declare that the state is a Hartree product of its components (a nuclear-electronic Hartree-Fock state): every pair sector
 * of the state that carries no tensor then has the zero cumulant, rho2_st = rho_s rho_t. A file whose <Model> line names NEO-HF
 * makes the declaration when it loads. Nothing else makes it: a sector without a tensor of a state that does not declare a
 * product has no pair data, and is never replaced by the product of the 1-RDMs (aim_mc_integrate_bie refuses it by name). The
 * declaration does not alter a sector that has a tensor. declared is 0 or 1; AIM_ERR_ARG otherwise. */
AIM_API int32_t aim_mc_state_declare_hartree_product(aim_mc_state *mc, int32_t declared);

AIM_API int32_t aim_mc_state_get_info(
    const aim_mc_state *mc,
    aim_mc_state_info *info_out);

AIM_API int32_t aim_mc_state_get_species_info(
    const aim_mc_state *mc,
    int32_t total_species_idx,
    aim_mc_species_info *info_out);

/* Copy an attached mixed pair tensor. With gamma_ea_out == NULL and capacity
 * == 0, query species_info_out (including symbol and dimensions) and
 * *n_values_out. Otherwise capacity must cover the full tensor; short buffers
 * return AIM_ERR_RANGE without copying any tensor elements. The returned data
 * are independent of the MC state. */
AIM_API int32_t aim_mc_state_get_species_ea_2rdm(
    const aim_mc_state *mc,
    int32_t quantum_species_idx,
    aim_mc_species_info *species_info_out,
    size_t capacity,
    double *gamma_ea_out,
    size_t *n_values_out);

/* Evaluate the mixed particle-counting density rho_es(r_e,r_s) in bohr^-6
 * by contracting the attached real tensor with the electron and species
 * orbital products at their respective Cartesian coordinates in bohr. Its
 * integral is N_e N_s. This density contains no charge or Coulomb factor.
 * The output is left unchanged on error. */
AIM_API int32_t aim_mc_state_eval_species_ea_pair_density(
    const aim_mc_state *mc,
    int32_t quantum_species_idx,
    const double electron_xyz[3],
    const double species_xyz[3],
    double *pair_density_out);

/* Exact molecular Coulomb expectation <q_e q_s / |r_e-r_s|> (Hartree) for
 * the selected electron/species state. Contracts every ordered element of
 * the verified real mixed tensor Gamma[i_e,a_s,j_e,b_s] once, with q_e=-1
 * and the signed species charge q_s; there is no 1/2 factor for a mixed pair.
 * Requires the complete particle-counting tensor accepted by
 * aim_mc_state_set_species_ea_2rdm, the matching real electron and GTO-species
 * orbital bases, and the caller's assurance that both 1-RDMs and the pair
 * tensor describe the same selected state. The legacy record has no explicit
 * state IDs, so AIM can verify basis dimensions, orthonormality, traces and
 * marginals, but cannot prove producer-side state identity. Unsupported or
 * failed contractions leave energy_out unchanged. */
AIM_API int32_t aim_mc_state_eval_species_ea_coulomb(
    const aim_mc_state *mc,
    int32_t quantum_species_idx,
    double *energy_out);

/* Expose Gamma_MC = sum_s (m_e/m_s) rho_s^(1) and total mass-weighted kinetic (G_mc, K_mc)
 * as standard thread-safe AIM callbacks for CP search, BK flow, and multipole approx density.
 * The source and the kinetic callback are views of mc, not copies: the user pointer of the source is mc, its center_xyz is
 * the state's own array and its n_scratch is the state's scratch size. A call that changes the state
 * (aim_mc_state_attach_electrons_wfn, aim_mc_state_attach_electrons_source, aim_mc_state_add_species_gto,
 * aim_mc_state_add_species_source) frees that array and builds it again, and may change the scratch size: take the source
 * and the scratch size of the kinetic callback again after such a call, and do not read the old ones. The same holds
 * after aim_mc_state_destroy, which frees the array for good. */
AIM_API int32_t aim_mc_state_as_density_source(
    const aim_mc_state *mc,
    aim_density_source *source_out);

AIM_API int32_t aim_mc_state_as_kinetic_source(
    const aim_mc_state *mc,
    aim_kinetic_eval_fn *eval_out,
    aim_int *n_scratch_out);

/* Evaluate total Gamma_MC jet and per-species breakdown at xyz. Out buffers are nullable;
 * when non-NULL, rho_species_out/G_species_out/K_species_out hold info.total_species doubles. */
AIM_API int32_t aim_mc_state_eval_point(
    const aim_mc_state *mc,
    const double xyz[3],
    double *gamma_mc_out,
    double grad_out[3],
    double hess_out[9],
    double *rho_species_out,
    double *G_species_out,
    double *K_species_out);

/* Integrate zero-flux basins defined by grad Gamma_MC . n = 0 using Biegler-Koenig flow
 * and accumulate every species' raw N_s, G_s, K_s, L_s over the shared Gamma_MC partition. */
AIM_API int32_t aim_mc_integrate_basins(
    aim_ctx *ctx,
    const aim_mc_state *mc,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_mc_basin_result *basins_out,
    aim_mc_report *report_out);

/* =========================================================================
 * Canonical basin interaction energies of the multicomponent selector fields (CONVENTIONS.md section 3, partition
 * punctured_maxwell_mc_field)
 * =========================================================================
 * The basins are the zero-flux basins of the field the state partitions (Gamma_MC for scalar electrons, Gamma_MC^rel for
 * four-component electrons), integrated by the adaptive ray integrator of the canonical routes, with the exterior to infinity.
 * The energy of a basin Omega is
 *     E_BIE(Omega) = T(Omega) + V(Omega),   T = sum_s G_s,   V = int_Omega u d3r,
 * with the gradient form G_s of every species (a Dirac electron: G_D = K_D + (1/4 m_e) Laplacian J^0_e) and u the field-energy
 * density of the slice: (1/8 pi)(|E_tot|^2 - sum_c |E_c|^2) over the species and the classical point charges c, plus the hole
 * terms (1/8 pi) sum_s q_s^2 sum_nu lambda_nu^s |E[g_nu^s]|^2 of each species' pair density (for N_s = 1 the hole cancels the
 * species' own Hartree self-field pointwise) and (1/4 pi) sum_{s<t} q_s q_t sum_m E[X_m^st] . E[Y_m^st] of the pair tensor
 * between two species (the non-product part of the pair density). Every row is a 3D density of the slice. The sum over all
 * basins is the energy of the state for any partition of space; the sum over the species of the two kinetic forms agrees on every
 * basin whose boundary has zero flux of the field, so the basin row is the same for the gradient and the Laplacian form. The
 * species-resolved G_s, K_s and L_s = K_s - G_s are reported with their forms; only their sum is defined. Raw sums only: nothing
 * is rescaled. A state that is outside the definition is refused by name (aim_mc_bie_report.refusal_code) with
 * AIM_ERR_UNSUPPORTED: mc_bie_pair_sector_absent, mc_bie_same_species_pair_absent, mc_bie_noninteger_particle_count,
 * mc_bie_electron_slot_absent, mc_bie_refused_electron_callback_density, mc_bie_refused_two_component_picture,
 * mc_bie_refused_ks_multicomponent, mc_bie_refused_external_field, mc_bie_refused_external_charges, mc_bie_refused_effective_core,
 * mc_bie_refused_species_callback_density, mc_bie_classical_assignment_ambiguous, mc_bie_multi_puncture_basin,
 * mc_bie_species_without_orbitals, mc_bie_too_many_species, mc_bie_basin_count, mc_bie_field_unresolved,
 * mc_bie_mixed_kinetic_family, mc_bie_reference_unavailable, mc_bie_refused_four_component_state,
 * mc_bie_supercritical_point_nucleus (point nucleus with Z >= (sqrt(3)/2) c on a 4c state), mc_bie_native_operator_absent,
 * mc_bie_operator_not_reproduced, mc_bie_operator_declaration_inapplicable, mc_bie_refused_dirac_species (the Dirac data of a
 * relativistic NEO-FCI state are absent: more than two quantum nuclei, or small components that are zero), mc_bie_refused_finite_nucleus
 * (the contact term of a finite nuclear charge radius is in the pair operator and is not located), mc_bie_refused_breit_retardation (the
 * retardation of the Breit interaction is in the pair operator and is not located).
 * Classical-charge replacement matches single-centre quantum species with mass >= 10 m_e (muons and nuclei, excluding positrons)
 * to unreplaced classical centres of equal positive charge within 1e-3 bohr; if any heavy positive species fails to replace a
 * classical nucleus while positive classical charges remain, a declared net charge (file or options) is required.
 * The state of the Dirac-Coulomb-Gaunt route of aim_run_fci (one electron, one or two quantum nuclei, all Dirac particles) is partitioned
 * with the Dirac kinetic energy density of every particle, G_D = K_D + (1/4 M) Laplacian J^0, and the Coulomb channels from the transition
 * densities of the natural spinors and the pair 2-RDMs, and the Gaunt interaction of each pair from the transition currents psi^+ alpha psi
 * of the natural spinors (V_gaunt_es, V_gaunt_ss; the energy density -(q q'/4 pi) sum_k E[J_k] . E[J'_k] of the slice); its operator is the
 * route's (DCG).
 * A pair sector that carries no tensor is never replaced by the product of the 1-RDMs unless the state declares a Hartree
 * product (aim_mc_state_declare_hartree_product, or <Model> NEO-HF in the file). */
#define AIM_MC_BIE_MAX_BASINS 64

typedef struct aim_mc_bie_options {
    double  population_tolerance;    /* electrons of Gamma, summed over the basins; <= 0 selects 5e-5, the canonical ray routes' default */
    double  energy_tolerance;        /* hartree, summed over the basins and the channels; <= 0 selects 3e-3. The cubature estimate counts the sampling errors it sees and is not a bound: the residuals of the fixtures are 1e-7 to 2e-5 at 1e-2 */
    int64_t max_rays;                /* per basin; <= 0 selects the integrator's budget */
    int32_t declare_hartree_product; /* 1: take a pair sector without a tensor as a Hartree product for this call */
    int32_t skip_reference;          /* 1: do not evaluate the independent analytic references */
    double  host_energy_ha;          /* the energy the host reports for the state (the NEO-FCI eigenvalue, the NEO-HF total) */
    int32_t has_host_energy;         /* 1: host_energy_ha is valid */
    int32_t has_net_charge;          /* 1: net_charge is valid; a state read from a file may declare its own (<Net Charge>) */
    double  net_charge;              /* the net charge of the state in elementary charges: the charges the energy contains (classical charges, species and electrons)
                                      * must add up to it, or the classical assignment is refused (mc_bie_classical_assignment_ambiguous) */
    /* The operator of a four-component electron sector. The operator is never read off the label of the file: 0 is accepted for a state of one
     * electron (no electron-electron interaction) and refused for any other (mc_bie_native_operator_absent: the exports of DIRAC-NEO carry no
     * operator record); AIM_4C_BIE_COULOMB, _GAUNT or _BREIT declares it, with provenance declared_by_caller in the report. With a host
     * energy the analytic energy of the declared operator must reproduce it to 1e-6 hartree before anything is integrated
     * (mc_bie_operator_not_reproduced); without one the row is marked declared_by_caller_unverified. Declaring an operator for nonrelativistic
     * electrons is refused (mc_bie_operator_declaration_inapplicable). */
    uint32_t operator_declaration;
    int32_t references_only;         /* 1: evaluate the analytic references and the operator and charge checks, integrate nothing: the report holds ref_*,
                                      * host_residual_ref and the operator provenance, and no basin (n_basins 0). Seconds, where the integration takes hours */
} aim_mc_bie_options;

typedef struct aim_mc_bie_basin {
    int32_t attractor_index;
    int32_t classical_origin;        /* the classical point charge at which the rays start (its number among the classical charges), -1: the attractor */
    int32_t classical_atom;          /* the nucleus of the electron wavefunction that charge is (its index in the file's nucleus list), -1 when none */
    int32_t converged;
    int32_t zero_flux;               /* 1: |T_G - T_K| is within the cubature estimate, the basin boundary is a zero-flux surface */
    double  attractor_xyz[3];
    double  Gamma_N;                 /* integral of the selector field */
    double  T_G;                     /* sum_s G_s: the kinetic term of the row */
    double  T_K;                     /* sum_s K_s */
    double  T_form_difference;       /* T_G - T_K = (1/4) oint d_n Gamma dS: zero on a zero-flux basin */
    double  V_cc;                    /* classical point charges with each other */
    double  V_ec;                    /* electrons with the classical charges */
    double  V_ee;                    /* electron self field and exchange-correlation holes */
    double  V_sc;                    /* quantum species with the classical charges */
    double  V_es;                    /* electrons with the quantum species, their fields and their cumulants */
    double  V_ss;                    /* quantum species with each other, their fields and their cumulants */
    double  V_gaunt_es;              /* the Gaunt interaction of the electrons with the quantum species, from the transition currents of the natural spinors */
    double  V_gaunt_ss;              /* the Gaunt interaction of the quantum species with each other */
    double  V_BIE;                   /* the sum of the eight field terms (the two Gaunt terms are zero outside a state of Dirac particles) */
    double  E_BIE;                   /* T_G + V_BIE */
    double  error_E;                 /* estimated cubature error of E_BIE (radial plus angular), hartree */
    double  error_N;
    int32_t n_species;
    aim_mc_species_basin species[AIM_MC_MAX_SPECIES]; /* N_s, G_s, K_s, L_s = K_s - G_s per species, the electrons first */
} aim_mc_bie_basin;

typedef struct aim_mc_bie_report {
    char    partition[32];           /* "punctured_maxwell_mc_field" */
    char    field_label[32];         /* "gamma_mc" or "gamma_mc_rel" */
    char    kinetic_form[16];        /* "gradient" */
    char    coordinate_frame[64];    /* the frame the state declares; only a lab_pinned state is the operator of a host total */
    char    operator_name[8];        /* "NR" (nonrelativistic Coulomb), "DC", "DCG" or "DCB" */
    char    operator_provenance[40]; /* nonrelativistic_hamiltonian, one_electron_state, fixed_by_producing_route, declared_by_caller, declared_by_caller_unverified */
    char    expectation_definition[96]; /* AGENTS.md item 9 (d): what the rows partition */
    char    rungs[192];              /* AGENTS.md item 9: which of the four rungs this result computes, and which it does not */
    double  net_charge;              /* sum of the charges the energy contains; NaN when the state declares none */
    int32_t n_basins;
    int32_t n_unconverged_basins;
    int32_t n_species;
    int32_t n_classical;             /* classical point charges the energy contains */
    int32_t product_declared;        /* the pair sectors without a tensor were taken as a Hartree product */
    int32_t selector_tier;
    int64_t n_points;
    /* sums over the basins, raw */
    double  sum_Gamma_N;
    double  sum_T_G, sum_T_K;
    double  sum_V_cc, sum_V_ec, sum_V_ee, sum_V_sc, sum_V_es, sum_V_ss, sum_V_gaunt_es, sum_V_gaunt_ss;
    double  sum_V_BIE, sum_E_BIE;
    double  sum_error_E;             /* sum of the estimated errors of the basins */
    double  sum_N_species[AIM_MC_MAX_SPECIES];
    double  sum_G_species[AIM_MC_MAX_SPECIES];
    /* independent analytic references (aim_ints contractions of the state's own tensors; NaN when not evaluated) */
    double  ref_T_species[AIM_MC_MAX_SPECIES];
    double  ref_V_cc, ref_V_ec, ref_V_ee, ref_V_sc, ref_V_es, ref_V_ss, ref_V_gaunt_es, ref_V_gaunt_ss;
    double  ref_E_total;             /* the analytic energy of the state: sum of the above */
    double  closure_residual_E;      /* sum_E_BIE - ref_E_total, raw */
    double  closure_residual_V[8];   /* sum of each field term minus its reference: cc, ec, ee, sc, es, ss, gaunt_es, gaunt_ss */
    double  closure_residual_T;      /* sum_T_G - the sum of ref_T_species */
    double  host_energy_ha;          /* the host's total, NaN when none was given */
    double  host_residual_ref;       /* ref_E_total - host_energy_ha */
    double  host_residual_E;         /* sum_E_BIE - host_energy_ha */
    /* the kinetic sum rule: sum over the species of (G_s - K_s) on every basin, the largest absolute value */
    double  max_abs_T_form_difference;
    int32_t status;                  /* AIM_OK, AIM_ERR_UNSUPPORTED (refused), AIM_ERR_CONVERGE */
    char    refusal_code[48];        /* the name of the refusal, empty when none */
    char    refusal_reason[256];
    /* the terms of the operator of the state whose energy the rows do not contain, by name, and their analytic energy. The rows of a
     * state of Dirac particles hold the kinetic energies, the Coulomb pair channels and the Gaunt interaction of each pair: every term
     * of the operator is located, and both are empty and 0. A route that leaves a term of its operator out of the rows lists it here;
     * host_residual_E (sum_E_BIE - host_energy_ha) then contains minus its energy and closure_residual_E is the sum against the
     * analytic energy of what the rows hold: neither is rescaled. */
    char    unlocated_terms[96];
    double  unlocated_energy_ha;
} aim_mc_bie_report;

AIM_API void aim_mc_bie_options_default(aim_mc_bie_options *opt);

AIM_API int32_t aim_mc_integrate_bie(
    aim_ctx *ctx,
    const aim_mc_state *mc,
    const aim_mc_bie_options *opt,   /* NULL: defaults */
    int32_t max_basins,              /* at most AIM_MC_BIE_MAX_BASINS */
    aim_mc_bie_basin *basins_out,
    aim_mc_bie_report *report_out);  /* required */

#ifdef __cplusplus
}
#endif

#endif /* AIM_GA_LCHEM_H */

/* include/aim/fci.h */
/*
 * aim/fci.h — Molecular Gaussian and prolate-spheroidal CI solvers.
 *
 * The one-electron ETO solver supports clamped two-center relativistic
 * calculations and the nonrelativistic limit. The two-electron ETO entry
 * uses a nonrelativistic singlet space in an axial electric field.
 *
 * The GTO solver uses Slater determinants for electronic systems and
 * species-product (tensor-product) states for one electron and one to four quantum protons
 * or deuterons (the dense CI for one or two, a matrix-free Davidson iteration
 * on the tensor-product space for three or four; the protons are distinguishable
 * lab-pinned sites, CONVENTIONS.md Section 4.15). One electron with clamped
 * nuclei has the no-pair Dirac route in the RKB span (enable_relativistic
 * without enable_neo_fci; aim_fci_write_state_wfx exports its four-component
 * state to `aim run`) and, nonrelativistically, a static magnetic field in a
 * London (GIAO) orbital basis. The full no-pair GTO model uses zero-field positive-energy
 * RKB projectors, both spin sectors at each distinguishable nuclear site,
 * and four-component Coulomb and Gaunt integrals (AIM_FCI_REL_DIRAC_COULOMB_BREIT
 * adds the Breit retardation). Static electric fields
 * couple to all components. Each quantum nucleus is modeled as a Dirac
 * spin-1/2 species. The RKB_LL comparator freezes a nuclear spin sector and
 * contracts two-body Coulomb integrals over the large components only.
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_FCI_H
#define AIM_FCI_H


#ifdef __cplusplus
extern "C" {
#endif

#define AIM_FCI_MAX_ROOTS 1024
/* Most quantum nuclei that the tensor-product NEO-FCI carries (one electron and up to four quantum Z == 1 nuclei). */
#define AIM_FCI_MAX_QUANTUM 4

enum aim_fci_relativistic_model {
    AIM_FCI_REL_NONE = 0,
    AIM_FCI_REL_DIRAC_COULOMB_GAUNT = 1,
    AIM_FCI_REL_RKB_LL = 2,
    AIM_FCI_REL_DIRAC_COULOMB_BREIT = 3 /* as 1, with the exact Breit retardation between every pair of species */
};

/* The four-component spinor state of a clamped-nuclei Dirac calculation (see aim_fci_result::state_4c). Opaque. */
typedef struct aim_fci_state4c aim_fci_state4c;

typedef struct aim_fci_config {
    const char *basis_name;        /* built-in Gaussian basis name, including "dyall-v2z" */
    const aim_wfn *template_basis_wfn; /* optional custom AO basis override (NULL uses basis_name) */
    const char *neo_basis_name;    /* "prot-sp", "prot-sp-iso", "prot-pb4-d", "nakai-3-sp" */
    int32_t net_charge;
    int32_t multiplicity;          /* electronic 2|M_S|+1 determinant sector, or 0 for the minimum by parity */
    int32_t n_roots;               /* 1 .. AIM_FCI_MAX_ROOTS */
    double  e_field_au[3];         /* uniform static electric field (Fx, Fy, Fz) */
    double  b_field_au[3];         /* uniform static magnetic induction (Bx, By, Bz) */
    double  gauge_origin_bohr[3];
    double  c_au;                  /* <= 0 uses AIM_C_AU when enable_relativistic == 1; >= 1e7 forces NR limit */
    int32_t clamped_bo;            /* 1 = lab-frame charges; 0 = CM-effective dipole charges. NEO basis sites stay lab-pinned */
    int32_t enable_neo_fci;        /* 1 = quantize Z == 1 nuclei in exact tensor-product NEO-FCI */
    int32_t enable_relativistic;   /* enum aim_fci_relativistic_model */
    int32_t finite_nucleus;        /* 1 = leading finite-charge-radius contact correction in finite-c GTO NEO */
    int32_t neo_solver;            /* nonrelativistic NEO-FCI: 0 = dense CI for one or two quantum nuclei and the matrix-free
                                    * Davidson iteration (aim_tp_ci.c) for three or four; 1 = the matrix-free iteration for
                                    * any number, as a cross-check of the dense route */
} aim_fci_config;

typedef struct aim_fci_result {
    int32_t nao;
    int32_t n_mo;
    int32_t n_alpha;               /* fixed electronic alpha/beta counts; both -1 in spinor CI */
    int32_t n_beta;
    int32_t n_det;
    int32_t n_roots;
    int32_t roots_cap;
    int32_t n_quantum_nuclei;
    double  total_mass_me;
    double  net_charge_au;
    double *energies_ha;           /* owned [roots_cap] state energies, hartree */
    double  nuclear_repulsion_ha;
    double  electronic_kinetic_ha;
    double  nuclear_kinetic_ha;
    double  nuclear_species_kinetic_ha[2];
    double  rel_energy_shift_ha;   /* finite-c E0 minus matched nonrelativistic E0, hartree */
    double  small_comp_elec;
    double  small_comp_nuc;
    double  nmr_sigma_iso_ppm[2];  /* total shielding, NaN if no current response was evaluated */
    double  nmr_sigma_dia_ppm[2];  /* projected GTO isotropic diamagnetic contribution,
                                    * 10^6 <1/r_eN>/(3 c^2), ppm */
    double  two_rdm_energy_err_ha;
    double  dipole_au[3];
    double  alpha_sos_au[9];
    double  transition_dipole_01_au[3];
    double  cusp_slope_ratio;      /* measured -(1 / 2 rho) d rho / dr|_{r->0.005} / Z_A */
    aim_wfn **root_wfn;            /* owned [roots_cap] electronic charge marginals; RKB_LL supplies ground-state large components */
    aim_mc_state *mc_state;        /* ground-state marginal species, available for NR and full DCG NEO-FCI; the electron slot of the
                                      DCG state (small components not zero) is a four-component density the state owns: the flux of the
                                      small-component density (AIM_MC_DIAG_SMALL_COMPONENT_FLUX) and the Dirac kinetic energy density are
                                      available; with one or two quantum nuclei the state also holds their spinors and the pair 2-RDMs, and
                                      its basin interaction energies hold the kinetic energies, the Coulomb channels and the Gaunt interaction of
                                      each pair (the contact term of a finite nuclear charge radius and the Breit retardation are refused by name) */
    double *transition_rdm_01_ao;  /* owned [nao*nao] spin-summed real <0|a† a|1> in the AO basis */
    aim_fci_state4c *state_4c;     /* owned, clamped one-electron Dirac runs only: the spinor state of every root,
                                    * for aim_fci_write_state_wfx; NULL for every other run */
    /* 1.2.0, appended so that the layout of the members above is that of earlier versions */
    double  nuclear_species_kinetic_all_ha[AIM_FCI_MAX_QUANTUM]; /* the kinetic energy of every quantum nucleus (zeros
                                    * beyond n_quantum_nuclei); the first two are repeated in nuclear_species_kinetic_ha */
    double  nuclear_site_overlap_max; /* tensor-product NEO-FCI: the largest overlap of two basis functions on different
                                    * quantum nuclei, the bound on the exchange that the Hartree product of distinguishable
                                    * sites leaves out (0 for one quantum nucleus) */
    double  neo_solver_residual;   /* matrix-free route: the residual norm of the converged Davidson vector, else 0 */
} aim_fci_result;

typedef struct aim_eto_dm_config {
    double  R_bohr;                /* internuclear separation (when Z_B == 0, auxiliary focus span; default 2.0) */
    double  Z_A;
    double  Z_B;                   /* set 0.0 for isolated one-center atom */
    double  mass_A_me;             /* <= 0 uses proton mass for Z=1 */
    double  mass_B_me;             /* <= 0 uses proton mass for Z=1 */
    double  c_au;                  /* <= 0 uses AIM_C_AU; >= 1e7 uses c -> inf Pauli limit */
    int32_t finite_nucleus;        /* 0 = point nucleus, 1 = Visscher-Dyall Gaussian erf(sqrt(zeta) r)/r */
    int32_t clamped_bo;            /* 1 = clamped nuclei, 0 = CM-frame effective charges + reduced mass */
    int32_t m_max;                 /* <= 0 -> 1 when transverse fields/B nonzero, else 0 */
    int32_t n_xi;                  /* 0 uses 8 */
    int32_t n_eta;                 /* 0 uses 5 */
    double  zeta_scale;            /* <= 0 scales the exponent with internuclear distance and charges */
    double  e_field_au[3];
    double  b_field_au[3];
    double  gauge_origin_bohr[3];
} aim_eto_dm_config;

typedef struct aim_eto_dm_result {
    double  c_used_au;
    double  R_bohr;
    double  E_total_ha;            /* electronic energy - c^2 + Z_A Z_B / R (Ha) */
    double  E_elec_ha;
    double  E_recoil_ha;
    double  T_beta_ha;             /* 2 c^2 <chi|chi> (or <T> in c -> inf limit) */
    double  T_D_ha;                /* <E_elec - V> */
    double  dipole_au[3];          /* CM/effective total dipole moment */
    double  orbital_mag_au[3];     /* NaN when the orbital/spin separation is unavailable */
    double  small_fraction;        /* <chi|chi> */
    double  z_bcp_bohr;            /* zero-flux axial BCP position (NaN if Z_B == 0 or transverse F) */
    double  rho_bcp;
    double  N_A;                   /* NaN for an unresolved interatomic surface */
    double  N_B;
    double  N_residual;            /* N_A + N_B - 1 */
    double  mu_A[3];
    double  mu_B[3];
    double  T_beta_A;
    double  T_beta_B;
    double  E_aim_A;
    double  E_aim_B;
    double  E_aim_sum;
    double  E_aim_closure_err;
    double  sigma_iso_A_ppm;        /* current response in ppm, model 1/c² at finite c; physical alpha² in the NR limit */
    double  sigma_A_in_A_ppm;
    double  sigma_A_in_B_ppm;
    double  sigma_iso_B_ppm;
    double  sigma_B_in_A_ppm;
    double  sigma_B_in_B_ppm;
    double  sigma_A_shift_err_ppm; /* Current-integral drift after shifting the magnetic gauge (+7,-5,+10) bohr */
    double  sigma_B_shift_err_ppm;
    double  chi_iso_au;
    double  cusp_slope_ratio_A;     /* Spherical density cusp ratio for the point-charge NR problem, else NaN */
    double  bcp_hessian_eig[3];    /* Spatial eigenvalues of the number density at its axial BCP, NaN if unavailable */
} aim_eto_dm_result;

/* Seven-node Chebyshev comparator, including the fitted equilibrium
 * and fitted clamped values. Keep this caller-allocated layout stable. */
typedef struct aim_eto_vib_result {
    double  R_eq_bohr;
    double  omega_vib_au;
    double  zpe_ha;
    double  E_v0_ha;
    double  alpha_par_bo;
    double  alpha_par_v0;
    double  alpha_perp_bo;
    double  alpha_perp_v0;
    double  sigma_A_bo_ppm;
    double  sigma_A_v0_ppm;
    double  sigma_B_bo_ppm;
    double  sigma_B_v0_ppm;
} aim_eto_vib_result;

typedef struct aim_eto_vib_jets {
    double  R_eq_bohr;               /* Stationary point from analytic dE/dR. */
    double  alpha_par_bo;            /* Axial -E_FF at R_eq from the stationary pencil. */
    double  alpha_par_stark_au;      /* Separate fixed-R axial Stark response at R_eq. */
    double  d2E_dR2_ha_bohr2;        /* Includes the derivative of the 1/R repulsion. */
    double  d3E_dR3_ha_bohr3;        /* Includes the derivative of the 1/R repulsion. */
    double  d2alpha_par_dR2_au_bohr2; /* Axial -E_RRFF at R_eq. */
    int32_t n_xi;                    /* Spatial m=0 basis orders used for the jets. */
    int32_t n_eta;
} aim_eto_vib_jets;

typedef struct aim_stark_closure_report {
    double  R_bohr;
    double  E0_ha;
    double  mu_z0_au;
    double  alpha_par_ff;
    double  alpha_par_sos;
    double  alpha_perp_ff;
    double  alpha_perp_sos;
    double  dN_A_dFz;
    double  dz_bcp_dFz;
    double  alpha_par_ct;
    double  alpha_par_pol;
    double  alpha_par_aim_sum;
    double  alpha_par_closure_err;
    double  alpha_par_origin_shift_err;
    double  c2_par_exact;
    double  c2_perp_exact;
    double  c2_par_bader_negT;
    double  c2_perp_bader_negT;
    double  c2_par_virial_identity;
    double  c2_par_aim_lchem;
    double  c2_perp_aim_lchem;
    double  E_aim_closure_err;
    double  T_elec_ha;
    double  T_nuc_ha;
    double  cusp_slope_ratio;
    /* A one-electron density that a diffuse basis makes change sign far out has zero surfaces. The zero-flux surface
     * between the two atoms ends where it meets one, and the regions beyond are not atoms (CONVENTIONS.md, K3 and
     * Principle 5): their population and responses are reported here and added to the sums of the closure, never
     * assigned to an atom. All are 0 and u_zero_surface is NaN when the density has no zero surface; alpha_par_outer
     * is NaN for a multicomponent density. alpha_par_aim_sum is the sum over the two atoms and the outer regions;
     * alpha_par_ct is the charge transfer between the two atoms, so alpha_par_pol = alpha_par_aim_sum - alpha_par_ct
     * contains alpha_par_outer. */
    double  N_outer;           /* electrons in the regions beyond the zero surfaces */
    double  dN_outer_dFz;      /* their first-order response to F_z */
    double  alpha_par_outer;   /* their share of alpha_par_aim_sum */
    double  u_zero_surface;    /* prolate u where the interatomic surface meets a zero surface, else NaN */
} aim_stark_closure_report;

AIM_API void aim_fci_config_default(aim_fci_config *cfg);
AIM_API void aim_eto_dm_config_default(aim_eto_dm_config *cfg);

/* Lab-frame, field-free multicomponent Hartree-Fock with one or two
 * distinguishable quantum hydrogen isotopes and a closed-shell electronic
 * determinant (also supports a single electron). Remaining nuclei are
 * classical point charges. Lengths in bohr, nuclear masses in electron masses.
 * Dense NEO-HF, NEO-FCI and multielectron FCI currently refuse Dyall v2z when
 * any electronic atomic number exceeds 10. The one-electron ordinary FCI path
 * has no dense ERI tensor and remains available at higher Z. Dyall v2z basis
 * construction admits H through Og, subject to each solver's other limits.
 * The nonrelativistic NEO-HF and tensor-product NEO-FCI routes return
 * AIM_ERR_RANGE when their known AIM-owned dense numeric workspace exceeds
 * 512 MiB. NEO-HF counts the combined ERI, one-body matrices and species
 * sectors; NEO-FCI also counts cross-species tensors and dense CI H/U using
 * retained nuclear ranks. Ordinary multielectron FCI keeps its existing
 * AO/MO integral-transform check. The separate relativistic NEO spinor route
 * is not covered by this NEO workspace estimate. These limits exclude
 * allocator overhead, basis/result objects and private BLAS/LAPACK or integral
 * backend scratch. Custom templates are judged by checked dimensions and
 * retained ranks rather than by atomic number alone. */
typedef struct aim_neo_hf_result {
    double energy_ha;
    double max_density_change;
    int32_t iterations, electron_nao, nuclear_nao;
} aim_neo_hf_result;

/* Nuclear "prot-pb4-d-cart" selects 4s3p2d Cartesian (25 functions).
 * Its current implementation supports electronic s,p shells. */
AIM_API int32_t aim_run_neo_hf(aim_ctx *ctx, int32_t n_atoms, const double *charges,
                               const double *atom_xyz_bohr, int32_t net_charge, int32_t n_quantum,
                               const int32_t *quantum_atoms_0based, const double *quantum_masses_me,
                               const char *electron_basis, const char *proton_basis,
                               aim_neo_hf_result *out);

AIM_API int32_t aim_run_fci(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *nuclear_masses_me,
    const double *atom_xyz_bohr,
    const aim_fci_config *cfg,
    aim_fci_result *out);

AIM_API void aim_fci_result_free(aim_fci_result *res);

/* Write the four-component state of root `root` of a clamped one-electron Dirac run (enable_relativistic with
 * enable_neo_fci == 0) as an AIM-WFX-3.0 file that `aim run` reads as a four-component state: the Kramers pair of the
 * root (the spinor and its time-reversed partner), the spinor alone occupied (a pure state, so the one electron has no
 * self-interaction in the pair density), the Hamiltonian label 4C-DC, the speed of light and the nuclear charge model
 * of the run. The scalar J^0 handle root_wfn[root] is the density of this same spinor. Returns AIM_ERR_UNSUPPORTED
 * (aim_last_error_detail names why) for a run that kept no spinor state (not relativistic, NEO, or the nonrelativistic
 * limit c >= 1e7, which has no small component). */
AIM_API int32_t aim_fci_write_state_wfx(const aim_fci_result *res, int32_t root, const char *path);

AIM_API int32_t aim_run_eto_dirac_maxwell(
    aim_ctx *ctx,
    const aim_eto_dm_config *cfg,
    aim_eto_dm_result *out);

/* Axial m=0 singlet space, field origin at the midpoint. The cusp ratio
 * uses the radial derivative of the spherical mean density divided by -2 Z rho. */
AIM_API int32_t aim_run_eto_2e_fci(
    aim_ctx *ctx,
    double R_bohr,
    double Z_A,
    double Z_B,
    double e_field_z_au,
    int32_t n_xi,
    int32_t n_eta,
    double *E0_ha_out,
    double *cusp_ratio_A_out);

/* Clamped one-electron isotope comparator with a seven-node Chebyshev fit. */
AIM_API int32_t aim_eval_eto_vibrational_isotope(
    aim_ctx *ctx,
    double mass_A_me,
    double mass_B_me,
    double c_au,
    int32_t finite_nucleus,
    aim_eto_vib_result *out);

/* Stationary clamped one-electron ETO derivatives for two unit charges,
 * with point (0) or finite Gaussian (1) nuclear attraction and 1/R repulsion.
 * The simple axial root must have an equilibrium within [1.8,2.2] bohr.
 * Above 128 spatial functions the mixed response returns AIM_ERR_UNSUPPORTED.
 * jets_out is required. A non-NULL comparator_out_opt also requests the
 * separate seven-node fit at its own equilibrium. Only success writes outputs.
 * No spectral fit supplies any jet. Magnetic and transverse R jets are unavailable. */
AIM_API int32_t aim_eval_eto_vibrational_isotope_jets(
    aim_ctx *ctx,
    double mass_A_me,
    double mass_B_me,
    double c_au,
    int32_t finite_nucleus,
    aim_eto_vib_result *comparator_out_opt,
    aim_eto_vib_jets *jets_out);

typedef enum aim_h2p_series_rung_id {
    AIM_H2P_RUNG_KEITH_BADER_ETO   = 0, /* Clamped nonrelativistic electronic ETO */
    AIM_H2P_RUNG_AIM_ETO           = 1, /* Clamped Dirac electronic ETO */
    AIM_H2P_RUNG_AIM_QUANTUM_NR    = 2, /* Two electronic channels and nonrelativistic nuclear radial DVR */
    AIM_H2P_RUNG_AIM_QUANTUM_REL   = 3  /* Dirac electronic channels with nonrelativistic nuclear radial DVR */
} aim_h2p_series_rung_id;

/* Unavailable scalar observables use NaN. A count or rank of -1 means
 * unavailable; read a signature only when its corresponding rank is valid. */
typedef struct aim_h2p_series_rung {
    int32_t rung_id;
    char    label[48];
    int32_t is_joint_manifold;       /* 0 = clamped nuclei, 1 = body-fixed J=0 radial/electronic density */
    char    expectation_definition[96]; /* explicit statement of what expectation value is reported */
    double  E0_ha;
    double  rel_shift_ha;            /* E0(c) - E0(c -> inf) */
    double  nu01_cm1;                /* v=0 -> v=1 fundamental vibrational frequency (NaN in clamped BO) */
    double  abs_err_vs_exp_ha;       /* |E0_ha - E_exp_ha| */
    double  abs_err_vs_exp_cm1;      /* |E0_ha - E_exp_ha| in cm^-1 */
    double  T_elec_ha;
    double  T_nuc_A_ha;
    double  T_nuc_B_ha;
    double  small_comp_elec;
    double  small_comp_nuc;
    double  exp_z_A_bohr;            /* <z_A> in CM frame */
    double  exp_z_B_bohr;            /* <z_B> in CM frame */
    double  exp_R_bohr;              /* <|R_B - R_A|> (equals R_cl in BO; <R>_Psi in joint) */
    double  exp_inv_R_au;            /* <1/|R_B - R_A|> (Jensen inequality: > 1/<R> in quantum) */
    double  exp_ze_rel_bohr;         /* <z_e - 0.5*(z_A + z_B)> midpoint asymmetry in HD+ */
    double  joint_R_star_bohr;       /* collinear joint-density critical point R* (NaN in BO) */
    double  joint_ze_rel_star_bohr;  /* collinear joint-density critical point z_e_rel* */
    int32_t joint_hess_rank;         /* normal joint Hessian rank (4 at non-degenerate 3-body collinear CP) */
    int32_t joint_hess_sig;          /* normal joint Hessian signature (-2 for (-,-,-,+)) */
    double  joint_N_A;               /* joint-manifold regional expectation <chi_{Omega_A^joint} N_e> */
    double  joint_N_B;               /* joint-manifold regional expectation <chi_{Omega_B^joint} N_e> */
    double  joint_delta_N_BA;        /* joint_N_B - joint_N_A */
    double  comp_line_N_A;           /* conditional electronic basin N_A along classical comparator line R_cl */
    double  comp_line_N_B;           /* conditional electronic basin N_B along classical comparator line R_cl */
    double  comp_line_delta_N_BA;    /* comp_line_N_B - comp_line_N_A */
    double  comp_line_z_bcp_bohr;    /* axial zero-flux BCP on classical comparator line */
    double  N_A;                     /* 3D electronic number-density basin population around H */
    double  N_B;                     /* 3D electronic number-density basin population around H or D */
    double  delta_N_BA;              /* N_B - N_A */
    double  z_bcp_bohr;              /* axial 3D space zero-flux BCP coordinate */
    double  mu_z_cm_au;              /* permanent dipole in the body-fixed center-of-mass frame */
    double  cusp_slope_ratio_A;      /* local radial slope on the clamped or conditional electronic slice */
    double  alpha_par_au;            /* DVR includes complementary clamped polarizability at three knots */
    double  alpha_perp_au;           /* DVR average of transverse ground-channel clamped response */
    double  stark_c2_exact_par;      /* d^2 E / (2 dF_z^2) = -0.5 alpha_par < 0 */
    double  stark_c2_model_par;      /* independently integrated regional energy curvature when available */
    double  stark_c2_exact_perp;     /* -alpha_perp/2; DVR uses the radial average above */
    double  stark_c2_model_perp;
    double  origin_shift_10bohr_err; /* |alpha_par(shifted +10 bohr) - alpha_par(0)| */
    double  lchem_energy_closure_err; /* maximum axial |E_A+E_B-E| over zero and ±F, Ha */
    double  nmr_sigma_A_ppm;         /* total shielding at site A, NaN on the DVR rungs */
    double  nmr_sigma_B_ppm;         /* total shielding at site B, NaN on the DVR rungs */
    int32_t space_cp_nbrc[4];        /* 3D spatial critical point counts {n, b, r, c} */
    int32_t spacetime_stationary_rank4; /* 4D spacetime rank on stationary eigenstate worldline (= 3) */
    int32_t spacetime_event_rank4;   /* 4D spacetime rank at driven/coherent event (= 4) */
    int32_t spacetime_event_sig4;    /* 4D spacetime signature at event (= -2: (-,-,-,+)) */
    double  spacetime_event_txyz[4]; /* (t, x, y, z) coordinates of 4D spacetime event */
    double  kinetic_c2_par;          /* axial field curvature coefficient of T_beta */
    /* Coherent number density of normalized |0> + 0.1 exp(-i gap t)|1>;
     * g/u electronic states for clamped nuclei, v=0,1 for radial DVR.
     * Coordinates (t in atomic units, xyz in bohr) are body-fixed and
     * relative to the nuclear midpoint; the nuclear radius is traced out.
     * Counts describe isolated axial CPs with rho > 1e-8 a0^-3. */
    double  spacetime_gap_ha;
    double  nmr_sigma_clamped_A_ppm; /* clamped electronic shielding, averaged over R on DVR rungs */
    double  nmr_sigma_clamped_B_ppm;
    double  nmr_sigma_dia_A_ppm;     /* atom-centered leading Pauli diamagnetic term, joint <1/r_eA> */
    double  nmr_sigma_dia_B_ppm;
    double  matrix_energy_closure_err_ha; /* max field-free and ±F projected Rayleigh residual (Ha), DVR */
    double  regional_c2_par[2];      /* F_z^2 coefficients of the separate regional energies, in atomic units */
} aim_h2p_series_rung;

typedef struct aim_h2p_series_report {
    int32_t is_hd_plus;              /* 0 = H2+, 1 = HD+ */
    double  R_bohr;
    double  classical_R_bohr;        /* registered classical comparator line separation */
    double  classical_nuclei_z_bohr[2]; /* {-0.5*R_cl, +0.5*R_cl} comparator nuclei positions */
    double  E_exp_ha;                /* threshold-derived energy: -D0 - ionization energy of the neutral fragment */
    double  D0_exp_cm1;              /* published spectroscopic dissociation energy D0 (cm^-1) */
    double  R_exp_bohr;              /* variational three-body reference <R> at v=N=0 (bohr) */
    double  nu01_exp_cm1;            /* published experimental v=0 -> v=1 fundamental (cm^-1) */
    double  gto_neo_fci_nr_E0_ha;    /* lab-pinned GTO NR NEO-FCI benchmark (for openLOWDIN/ChronusQ parity) */
    double  gto_neo_fci_4c_E0_ha;    /* field-free Dirac-Coulomb-Gaunt; distinguishable quantum nuclear sites */
    aim_h2p_series_rung rungs[4];
    /* Independent spin-averaged three-body Pauli benchmark, through order
     * alpha^2 with finite masses. Its variational scalar J=0 ground state
     * and J=1 magnetic response use the same radial and prolate basis sizes. */
    double  sigma_pauli_ppm[2];        /* isotropic nuclear shieldings, H and H/D */
    double  sigma_pauli_electron_ppm;  /* 10^6 (1 - |g_bound|/2) at this order */
    double  sigma_pauli_ground_energy_ha;
    int32_t sigma_pauli_modes_radial;  /* sine modes in the internuclear separation */
    int32_t sigma_pauli_nxi;           /* electronic prolate radial functions */
    int32_t sigma_pauli_neta;          /* electronic prolate angular functions */
} aim_h2p_series_report;

/* Diatomic aligned along z. Evaluates exact analytic response and closures at
 * F = 0 via Rayleigh-Schrodinger perturbation theory. Regional properties
 * unavailable for a model are NaN. */
AIM_API int32_t aim_eval_stark_closure(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *nuclear_masses_me,
    const double *atom_xyz_bohr,
    const char *basis_name,
    int32_t clamped_bo,
    int32_t enable_neo_fci,
    aim_stark_closure_report *out);

/* Zero R requests the default 2 bohr. A positive comparator radius must lie
 * inside the radial DVR knot interval. Analytic perturbation response is used
 * across all four rungs without finite-difference field steps. */
AIM_API int32_t aim_eval_h2p_hd_series(
    aim_ctx *ctx,
    int32_t is_hd_plus,
    double R_bohr,
    const char *e_basis_name,
    const char *neo_basis_name,
    aim_h2p_series_report *out);

/* Constants set of the H2+/HD+ precision benchmark. CODATA2018 is the default: the set of the literature tables
 * (Korobov et al.) whose frequencies are the benchmark's references, so the comparison with them is meaningful;
 * CODATA2014 is the set of the earlier tables. CODATA2022 is aim's own set (aim/constants.h): no published reference
 * frequency exists for it, so nu01_nr_ref_mhz, nu01_korobov_ref_mhz and nu01_diff_korobov_mhz are NaN there. The
 * command line prints the shift of the fundamental frequency from the set in use to CODATA2022 on a line of its own. */
typedef enum aim_ion_constants_preset {
    AIM_ION_CONSTANTS_CODATA2018 = 0,
    AIM_ION_CONSTANTS_CODATA2014 = 1,
    AIM_ION_CONSTANTS_CODATA2022 = 2
} aim_ion_constants_preset;

typedef struct aim_ion_precision_config {
    int32_t constants_preset;
    int32_t is_hd_plus;
    int32_t nr_grid;
    int32_t np_u;
    int32_t np_th;
    int32_t n_j1_cusp;
    int32_t n_quad_bethe;
    int32_t include_deuteron_pol;
    double ias_tol;
    double bethe_lambda1_au;
    double bethe_lambda2_au;
    double araki_rho1_au;
    double araki_rho2_au;
} aim_ion_precision_config;

typedef struct aim_ion_operator_closure {
    double total;
    double omega[2];
    double raw_sum;
    double residual;
    double geom_omega[2];
} aim_ion_operator_closure;

typedef struct aim_ion_level_report {
    int32_t v_vib;
    double energy_nr_au;
    double energy_nr_coarse_au;
    double energy_nr_diff_au;
    double electron_norm_omega[2];
    double electron_norm_sum;
    double electron_norm_geom[2];
    double t_e_g_au;
    double t_e_k_au;
    double t_e_l_au;
    double t_a_g_au;
    double t_a_k_au;
    double t_a_l_au;
    double t_b_g_au;
    double t_b_k_au;
    double t_b_l_au;
    aim_ion_operator_closure t_e;
    aim_ion_operator_closure t_a;
    aim_ion_operator_closure t_b;
    aim_ion_operator_closure t_total;
    aim_ion_operator_closure v_ea;
    aim_ion_operator_closure v_eb;
    aim_ion_operator_closure v_ab;
    aim_ion_operator_closure v_total;
    double dilation_flux_g_omega[2];
    double dilation_flux_k_omega[2];
    double dilation_flux_l_omega[2];
    double dilation_flux_l_surface;
    double virial_2t_plus_v_au;
    double virial_abs_residual_au;
    double r_joint_au;
    double inv_r_joint_au;
    double jensen_gap_au;
    aim_ion_operator_closure delta_ea;
    aim_ion_operator_closure delta_eb;
    double delta_ea_drachman;
    double delta_eb_drachman;
    double delta_ea_drachman_diff;
    double delta_eb_drachman_diff;
    aim_ion_operator_closure pe4;
    double pe4_drachman;
    double pe4_drachman_diff;
    aim_ion_operator_closure pa4;
    aim_ion_operator_closure pb4;
    aim_ion_operator_closure r_ae;
    aim_ion_operator_closure r_be;
    aim_ion_operator_closure r_ab;
    double bp_kin_omega[2];
    double bp_darwin_p_omega[2];
    double bp_darwin_p_total_au;
    double bp_orbit_orbit_omega[2];
    double bp_recoil_total_au;
    double fns_a_au;
    double fns_b_au;
    double fns_deut_pol_au;
    double fns_total_au;
    double e_alpha2_total_au;
    double e_alpha2_neg_cm1;
    double e_4c_match_supplement_au;
    double bethe_lnk0_3body;
    double bethe_lnk0_fixed_control;
    double bethe_dv_au;
    double bethe_j2_au;
    double bethe_dv_ratio_diff;
    double bethe_low_int_au;
    double bethe_med_int_au;
    double bethe_tail_int_au;
    double bethe_chi_pair[2][2];
    double bethe_chi_pair_sum;
    double bethe_chi_pair_residual;
    double bethe_lnk0_lambda1;
    double bethe_lnk0_lambda2;
    double bethe_cutoff_match_diff;
    double araki_q_ea_ibp;
    double araki_q_eb_ibp;
    double araki_q_ea_ball1;
    double araki_q_eb_ball1;
    double araki_q_ea_ball2;
    double araki_q_eb_ball2;
    double araki_ball_regulator_diff;
    double araki_q_ab;
    double e_alpha3_se_vp_au;
    double e_alpha3_recoil_au;
    double e_alpha3_fns_au;
    double e_alpha3_total_au;
    double e_alpha3_neg_cm1;
    double e_alpha4_au;
    double e_alpha5_au;
    double e_alpha6_au;
    double e_4plus_high_au;
    double e_total_qed_au;
    double topo_3d_spatial_z0;
    double topo_4d_worldline_r_bohr;
    double topo_4d_worldline_gap;
    double topo_comp_clamped_e_au;
    double topo_comp_r_cl_bohr;
} aim_ion_level_report;

typedef struct aim_ion_precision_report {
    int32_t constants_preset;
    int32_t is_hd_plus;
    double m_a_au;
    double m_b_au;
    double alpha_inv;
    double rydberg_mhz;
    double ha_to_mhz;
    double ha_to_cm1;
    double ias_max_flux_residual;
    aim_ion_level_report levels[2];
    double nu01_nr_mhz;
    double nu01_nr_coarse_mhz;
    double nu01_nr_ref_mhz;
    double nu01_alpha2_mhz;
    double nu01_alpha2_fns_mhz;
    double nu01_alpha2_total_mhz;
    double nu01_alpha3_se_vp_mhz;
    double nu01_alpha3_recoil_mhz;
    double nu01_alpha3_bethe_fixed_ctrl_mhz;
    double nu01_alpha4_mhz;
    double nu01_alpha5_mhz;
    double nu01_alpha6_mhz;
    double nu01_total_mhz;
    double nu01_korobov_ref_mhz;
    double nu01_exp_ref_mhz;
    double nu01_diff_korobov_mhz;
    double nu01_diff_exp_mhz;
} aim_ion_precision_report;

AIM_API void aim_ion_precision_config_default(
    aim_ion_precision_config *cfg,
    int32_t is_hd_plus);

AIM_API int32_t aim_eval_ion_precision_benchmark(
    aim_ctx *ctx,
    const aim_ion_precision_config *cfg,
    aim_ion_precision_report *out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_FCI_H */

/* include/aim/rdm.h */
/*
 * aim/rdm.h — Species-labelled dense reduced-density-matrix archive
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_RDM_H
#define AIM_RDM_H


#ifdef __cplusplus
extern "C" {
#endif

#define AIM_RDM_INDEX_CANONICAL_V1 "aim.rdm.normal_ordered.v1"
#define AIM_RDM_METRIC_ORTHONORMAL_DELTA "orthonormal_delta"

typedef struct aim_rdm_archive aim_rdm_archive;

/* Input records and borrowed info views use const pointers. The copy functions
 * return independently allocated structs with deep-copied data; release those
 * structs only with the matching *_copy_destroy function. */
typedef struct aim_rdm_state {
    int64_t state_id;                 /* stable, file-local zero-based identifier */
    const char *producer;             /* optional */
    const char *method;               /* optional */
    int32_t has_native_root;          /* 0 or 1 */
    int64_t native_root;              /* valid when has_native_root is 1 */
    int32_t root_index_base;          /* 0 or 1 */
    int32_t root_resolved;            /* 0 or 1; a present root must be >= its index base */
    int32_t has_ensemble_id;          /* 0 or 1; groups ensemble components */
    int64_t ensemble_id;
    const char *ensemble_label;       /* optional source text, distinct from stable ensemble_id */
    int32_t has_ensemble_member;      /* 0 or 1; distinguishes unknown membership from a false value */
    int32_t ensemble_member;          /* 0 or 1; true means the state belongs to the ensemble */
    const char *symmetry;             /* optional */
    const char *spin_sector;          /* optional */
    int32_t has_multiplicity;         /* 0 or 1 */
    int32_t multiplicity;             /* valid when has_multiplicity is 1 */
    int32_t has_spin_projection;      /* 0 or 1 */
    double spin_projection;           /* finite when present */
    const char *label;                /* optional */
    int32_t has_energy;               /* 0 or 1 */
    double energy;                    /* finite when present, hartree */
    int32_t has_ensemble_weight;      /* 0 or 1 */
    double ensemble_weight;           /* finite and nonnegative when present */
    int32_t solved;                   /* 0 or 1 */
    int32_t converged;                /* 0 or 1; implies solved */
    int32_t selected;                 /* 0 or 1; only explicitly selected states are marked */
    const char *data_status;          /* optional unresolved/status reason */
} aim_rdm_state;

/* A link references an RDM tensor or the primary WFX orbital payload; it never
 * owns or copies tensor values. WFX ordinals are one-based and rank-local.
 * record_id == -1 is reserved for metadata-only/legacy links and selected
 * primary-orbital payloads. RDM_BLOCK links must resolve to an archive tensor. */
typedef struct aim_rdm_wfx_link {
    int64_t state_id;
    int64_t record_id;                /* -1 only for metadata-only or primary payload */
    uint64_t rank;
    int32_t wfx_ordinal;              /* one-based ordinal within this rank/storage block */
    const char *density_kind;         /* required token; PRIMARY_ORBITALS for primary payload */
    const char *storage;              /* RDM_BLOCK, PRIMARY_ORBITALS, or METADATA_ONLY */
} aim_rdm_wfx_link;

/* Orbital maps compose a child function basis from a named parent basis. A
 * shared map uses state_id == -1 (values below -1 are invalid); a state-specific map names its owning state.
 * Coefficients are row-major [n_parent_functions,n_functions]. When present,
 * active_to_parent has n_functions entries and maps each child column to its
 * column in the full parent orbital ordering. */
typedef struct aim_rdm_basis_map {
    const char *basis_id;             /* unique stable ID referenced by RDM basis_by_axis */
    const char *parent_basis_id;      /* stable parent map ID or canonical /basis ID */
    int64_t state_id;                 /* -1 shared; otherwise a file-local state ID */
    uint64_t n_parent_functions;
    uint64_t n_functions;
    const double *coefficients_real;  /* n_parent_functions * n_functions */
    const double *coefficients_imag;  /* optional, same shape */
    const uint64_t *active_to_parent; /* optional, n_functions entries */
} aim_rdm_basis_map;

/* A canonical basis is an explicit graph root, with an opaque stable ID and
 * function count. State ID -1 is the reserved shared-map sentinel. */
typedef struct aim_rdm_basis_root {
    const char *basis_id;
    uint64_t n_functions;
} aim_rdm_basis_root;

#define AIM_RDM_COVERAGE_AVAILABLE "AVAILABLE"
#define AIM_RDM_COVERAGE_ACTIVE_SPACE_ONLY "ACTIVE_SPACE_ONLY"
#define AIM_RDM_COVERAGE_APPROXIMATE "APPROXIMATE"
#define AIM_RDM_COVERAGE_UNAVAILABLE "UNAVAILABLE"
#define AIM_RDM_COVERAGE_NOT_EXPORTED "NOT_EXPORTED"
#define AIM_RDM_COVERAGE_NOT_APPLICABLE "NOT_APPLICABLE"

/* Explicit availability for one state's ordered species sector, rank, and
 * density kind. A present tensor record is required for the first three
 * statuses; absence of a tensor alone never supplies a coverage conclusion. */
typedef struct aim_rdm_coverage {
    int64_t state_id;
    uint64_t rank;
    size_t species_count;             /* must equal rank */
    const char *const *species_by_leg;/* ordered particle legs, species_count entries */
    const char *density_kind;
    const char *status;               /* one AIM_RDM_COVERAGE_* token */
    const char *reason;               /* optional */
} aim_rdm_coverage;

/* Dense row-major tensor with 2*rank axes. Canonical axis order is the
 * normal-ordered creation axes followed by annihilation axes in particle-leg
 * order: (p_1,...,p_k,q_1,...,q_k). Axis i is contracted with axis rank+i.
 * Per-axis tags and dimensions use that same order.
 *
 * source_axis_permutation, when supplied, maps each canonical axis to its
 * source axis. For legacy chemist P2[p,q,r,s], the canonical data order is
 * [p,r,q,s], so this map is [0,2,1,3]. */
typedef struct aim_rdm_record {
    int64_t record_id;                /* stable, file-local identifier */
    int64_t bra_state_id;
    int64_t ket_state_id;
    uint64_t rank;                    /* k; zero denotes a scalar record */
    size_t n_axes;                    /* must equal checked 2*rank */
    const char *const *species_by_axis;        /* n_axes entries, nonempty */
    const char *const *basis_by_axis;          /* n_axes entries, nonempty */
    const char *const *spin_component_by_axis; /* n_axes entries; NULL entry means unspecified */
    const uint64_t *dimensions;       /* n_axes positive extents */
    size_t value_count;               /* must equal checked product(dimensions), or 1 for rank zero */
    const double *real_values;        /* value_count finite entries */
    const double *imag_values;        /* optional; NULL means identically real */
    const char *density_kind;         /* required, nonempty token */
    const char *normalization;         /* required, nonempty token */
    const char *basis_scope;           /* required, nonempty token */
    const char *representation;        /* required, nonempty token */
    const char *index_convention;      /* required; AIM_RDM_INDEX_CANONICAL_V1 */
    const char *source_index_convention; /* optional source-order token */
    const uint64_t *source_axis_permutation; /* optional n_axes permutation */
    const char *metric_convention;     /* required, nonempty token */
    const char *label;                 /* optional */
    int32_t has_trace;                /* 0 or 1; declared complex trace */
    double trace_real;
    double trace_imag;
    int32_t has_expected_trace;       /* 0 or 1 */
    double expected_trace_real;
    double expected_trace_imag;
    double trace_tolerance;           /* finite, nonnegative relative tolerance */
    int32_t trace_verified;           /* 0 or 1; required for externally verified traces */
} aim_rdm_record;

AIM_API int32_t aim_rdm_archive_create(aim_rdm_archive **out);
AIM_API void aim_rdm_archive_destroy(aim_rdm_archive *archive);
/* Read the archived identities and tensors from WFX or AIM-H5 without
 * choosing a state or constructing a scalar wavefunction. */
AIM_API int32_t aim_rdm_archive_load(const char *path, aim_rdm_archive **out);
AIM_API int32_t aim_rdm_archive_add_state(aim_rdm_archive *archive, const aim_rdm_state *state);
AIM_API int32_t aim_rdm_archive_add_record(aim_rdm_archive *archive, const aim_rdm_record *record);
AIM_API int32_t aim_rdm_archive_add_wfx_link(aim_rdm_archive *archive, const aim_rdm_wfx_link *link);
AIM_API int32_t aim_rdm_archive_select_state(aim_rdm_archive *archive, int64_t state_id);
AIM_API int32_t aim_rdm_archive_add_basis_root(aim_rdm_archive *archive, const aim_rdm_basis_root *root);
AIM_API int32_t aim_rdm_archive_add_basis_map(aim_rdm_archive *archive, const aim_rdm_basis_map *map);
AIM_API int32_t aim_rdm_archive_set_wfx_orbital_basis_id(aim_rdm_archive *archive, const char *basis_id);
AIM_API int32_t aim_rdm_archive_get_wfx_orbital_basis_id(const aim_rdm_archive *archive,
                                                         const char **basis_id_out);
AIM_API int32_t aim_rdm_archive_add_coverage(aim_rdm_archive *archive, const aim_rdm_coverage *coverage);
AIM_API int32_t aim_rdm_archive_clone(const aim_rdm_archive *archive, aim_rdm_archive **out);
AIM_API size_t aim_rdm_archive_state_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_record_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_wfx_link_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_basis_root_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_basis_map_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_coverage_count(const aim_rdm_archive *archive);
/* Info views borrow strings, arrays, and tensor data until archive destruction. */
AIM_API int32_t aim_rdm_archive_state_info(const aim_rdm_archive *archive, size_t index, aim_rdm_state *out);
AIM_API int32_t aim_rdm_archive_record_info(const aim_rdm_archive *archive, size_t index, aim_rdm_record *out);
AIM_API int32_t aim_rdm_archive_wfx_link_info(const aim_rdm_archive *archive, size_t index, aim_rdm_wfx_link *out);
AIM_API int32_t aim_rdm_archive_basis_root_info(const aim_rdm_archive *archive, size_t index, aim_rdm_basis_root *out);
AIM_API int32_t aim_rdm_archive_basis_map_info(const aim_rdm_archive *archive, size_t index, aim_rdm_basis_map *out);
AIM_API int32_t aim_rdm_archive_coverage_info(const aim_rdm_archive *archive, size_t index, aim_rdm_coverage *out);
/* Copy accessors allocate a struct and deep-copy all owned content. */
AIM_API int32_t aim_rdm_archive_state_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_state **out);
AIM_API int32_t aim_rdm_archive_record_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_record **out);
AIM_API int32_t aim_rdm_archive_wfx_link_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_wfx_link **out);
AIM_API int32_t aim_rdm_archive_basis_map_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_basis_map **out);
AIM_API int32_t aim_rdm_archive_coverage_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_coverage **out);
AIM_API void aim_rdm_state_copy_destroy(aim_rdm_state *copy);
AIM_API void aim_rdm_record_copy_destroy(aim_rdm_record *copy);
AIM_API void aim_rdm_wfx_link_copy_destroy(aim_rdm_wfx_link *copy);
AIM_API void aim_rdm_basis_map_copy_destroy(aim_rdm_basis_map *copy);
AIM_API void aim_rdm_coverage_copy_destroy(aim_rdm_coverage *copy);

/* Return an independent deep copy of the complete state/RDM archive attached to wfn. */
AIM_API int32_t aim_wfn_rdm_archive_copy(const aim_wfn *wfn, aim_rdm_archive **out);

/* The pair density of the selected coupled-cluster state in an RDM archive (CONVENTIONS.md 4.9): the stored block, which is
 * the Hermitian part (P+P^+)/2 of the host's raw pair density, and the raw density in the record of kind <KIND>_RAW, which
 * aim never uses for a result. The norms are measured here, on the raw record, and not taken from the host:
 * antihermitian_* is (P-P^+)/2 over every element of the canonical tensor, hermitian_residual the largest difference of
 * the stored block from (P+P^+)/2 of the raw one. A raw record that is absent leaves the norms at -1. When the state has a
 * coupled-cluster 1-RDM but no stored pair, the host's rank-two coverage entry is reported: its status and the code that
 * opens its reason (cc_pair_density_too_large, eom_cc_pair_density_unsupported, ...). */
typedef struct aim_cc_pair_report {
    int32_t density_kind;          /* AIM_WFX_CC_LAMBDA_UNRELAXED or AIM_WFX_EOM_CC_UNRELAXED, -1 when the state is of no such kind */
    int32_t has_stored_record;     /* the Hermitian-part record is in the archive */
    int32_t has_raw_record;        /* the raw record is in the archive */
    int32_t spin_summed;           /* 1: spatial orbitals, spin summed; 0: spin orbitals (spinors) */
    uint64_t n_orbitals;           /* extent of each axis of the pair records, 0 when there is none */
    double antihermitian_max;      /* max |P - P^+|/2 of the raw record, -1 when absent */
    double antihermitian_fro;      /* Frobenius norm of the same, -1 when absent */
    double hermitian_residual;     /* max |stored - (P+P^+)/2|, -1 when either record is absent */
    double raw_trace_real;         /* trace of the raw record (N(N-1)), NaN when absent */
    char coverage_status[24];      /* status of the rank-two coverage entry of the state ("" when it has none) */
    char coverage_code[64];        /* the code that opens its reason, "" when the reason has none */
} aim_cc_pair_report;

/* AIM_OK with the report filled when the selected state of the archive has a coupled-cluster 1-RDM (kind in
 * report->density_kind); AIM_ERR_UNSUPPORTED for a state of any other kind (the report is then zeroed with kind -1). */
AIM_API int32_t aim_rdm_archive_cc_pair_report(const aim_rdm_archive *archive, aim_cc_pair_report *report);
/* The same for the archive of a WFX or AIM-H5 file, on any of its routes (scalar or spinor). */
AIM_API int32_t aim_cc_pair_report_load(const char *path, aim_cc_pair_report *report);
/* The same for a loaded scalar handle (the archive it was read with). */
AIM_API int32_t aim_wfn_cc_pair_report(const aim_wfn *wfn, aim_cc_pair_report *report);

#ifdef __cplusplus
}
#endif

#endif /* AIM_RDM_H */

/* include/aim/kr_gasscf.h */
/*
 * aim/kr_gasscf.h — Native complex Kramers-restricted state-averaged GASSCF
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_KR_GASSCF_H
#define AIM_KR_GASSCF_H


#ifdef __cplusplus
extern "C" {
#endif

typedef struct aim_kr_gasscf_result aim_kr_gasscf_result;
typedef struct aim_kr_gasscf_symmetry_catalog aim_kr_gasscf_symmetry_catalog;

/* Exact identities for finite double-group corepresentations in the native
 * positive-energy span. `corepresentation` is an opaque, case-sensitive
 * token tied to `symmetry_fingerprint`; it is not a conventional Mulliken
 * label. `real_irrep_dimension` and `schur_dimension` describe the generated
 * real irrep. `state_count` is the minimum complex CI root count for one
 * time-reversal-closed corepresentation bundle at the reported T^2. */
typedef struct aim_kr_gasscf_corepresentation_identity {
    const char *double_group;
    const char *symmetry_fingerprint;
    const char *corepresentation;
    int32_t real_irrep_dimension;
    int32_t schur_dimension;          /* 1, 2, or 4 */
    int32_t central_character;        /* +1 single-valued or -1 spinorial */
    int32_t time_reversal_square;     /* fixed by electron parity */
    int32_t state_count;              /* roots in one complete T-compatible bundle */
} aim_kr_gasscf_corepresentation_identity;

/* A whole exact double-group corepresentation request. `multiplet_ordinal`
 * is zero-based among energy-isolated bundles of this identity in the fixed
 * Kramers-pair GAS determinant space. `raw_weight` is the total bundle weight
 * and is divided equally among its `state_count` rows. The constructor checks
 * the representation type and dimensions internally; the solve resolves the
 * exact token against the native double-group action and refuses a stale or
 * mismatched identity. */
typedef struct aim_kr_gasscf_corepresentation_request {
    int32_t has_bundle_id;
    int64_t bundle_id;
    const char *double_group;
    const char *symmetry_fingerprint;
    const char *corepresentation;
    int32_t real_irrep_dimension;
    int32_t schur_dimension;
    int32_t central_character;
    int32_t time_reversal_square;
    int32_t state_count;
    int64_t multiplet_ordinal;
    double raw_weight;
} aim_kr_gasscf_corepresentation_request;

enum aim_kr_gasscf_operator_kind {
    AIM_KR_GASSCF_DC = 1,
    AIM_KR_GASSCF_DCG = 2,
    AIM_KR_GASSCF_DCB = 3
};

/* The operation counts always refer to a finite set. An atomic or axial
 * subgroup certificate does not resolve continuous J or Omega sectors. */
enum aim_kr_gasscf_symmetry_scope {
    AIM_KR_GASSCF_SYMMETRY_UNKNOWN = 0,
    AIM_KR_GASSCF_FINITE_POINT_GROUP = 1,
    AIM_KR_GASSCF_ATOMIC_FINITE_SUBGROUP = 2,
    AIM_KR_GASSCF_AXIAL_FINITE_SUBGROUP = 3
};

/* Native geometry and solver controls. The primitive pair list is in the
 * canonical order of the complete native positive-energy span: one entry per
 * Kramers pair, ordered by the smaller spinor index. `pair_space` entries are
 * -1 for doubly occupied inactive pairs, 0..n_gas-1 for GAS pairs, and n_gas
 * for external virtual pairs. GAS sizes count Kramers pairs; cumulative
 * electron bounds count electrons. */
typedef struct aim_kr_gasscf_spec {
    int32_t operator_kind;           /* AIM_KR_GASSCF_DC, _DCG or _DCB */
    int32_t n_electrons;             /* total electrons, including doubly occupied inactive pairs */
    int32_t n_kramers_pairs;         /* must match the native span built from basis/options */
    const int32_t *pair_space;       /* [n_kramers_pairs] */
    int32_t n_gas;                   /* 1..AIM_GASSCF_MAX_SPACES */
    int32_t gas_norb[AIM_GASSCF_MAX_SPACES];
    int32_t cum_min[AIM_GASSCF_MAX_SPACES];
    int32_t cum_max[AIM_GASSCF_MAX_SPACES];
    const char *basis_name;          /* built-in STO-3G, cc-pVDZ, aug-cc-pVDZ, 6-31G**, EPR, or Dyall v2z; solver caps still apply */
    const double *nuclear_zeta;      /* nullable [n_atoms], bohr^-2; NULL means point nuclei */
    double c_light;                  /* atomic units; <= 0 selects AIM_C_AU */
    double overlap_relative_cutoff;  /* <= 0 selects 1e-12 */
    double positive_gap_minimum_ha;  /* <= 0 requires a strictly positive computed P-/P+ gap */
    double eigensolver_tolerance;    /* <= 0 selects 1e-8 */
    int32_t max_determinants;        /* 1..128 in this bounded dense source slice */
    int32_t max_iterations;          /* <= 0 selects 100 */
    int32_t max_backtracks;          /* <= 0 selects 8 */
    int32_t accept_unconverged;      /* 0 returns NULL; 1 retains a valid last step and its complex RDMs */
    double grad_tolerance;           /* <= 0 selects 1e-6 */
    double residual_tolerance;       /* <= 0 selects 1e-7 */
    double degeneracy_tolerance;     /* <= 0 selects 1e-8 */
    double numerical_tolerance;      /* <= 0 selects 1e-9 */
    double initial_trust_radius;     /* <= 0 selects 0.1 */
} aim_kr_gasscf_spec;

/* Build the exact finite double-group corepresentation catalog for this
 * native geometry, basis and electron parity. It constructs the certified
 * positive-energy span and refuses incomplete spatial or spinor group
 * actions. The catalog does not solve the requested CI sector or certify a
 * particular Kramers-pair GAS determinant list. */
AIM_API int32_t aim_kr_gasscf_symmetry_catalog_create(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz_bohr,
    const aim_kr_gasscf_spec *spec,
    aim_kr_gasscf_symmetry_catalog **catalog_out);
AIM_API void aim_kr_gasscf_symmetry_catalog_destroy(aim_kr_gasscf_symmetry_catalog *catalog);
AIM_API int32_t aim_kr_gasscf_symmetry_catalog_operation_count(
    const aim_kr_gasscf_symmetry_catalog *catalog);
AIM_API size_t aim_kr_gasscf_symmetry_catalog_corepresentation_count(
    const aim_kr_gasscf_symmetry_catalog *catalog);
AIM_API int32_t aim_kr_gasscf_symmetry_catalog_corepresentation(
    const aim_kr_gasscf_symmetry_catalog *catalog,
    size_t index,
    aim_kr_gasscf_corepresentation_identity *identity_out);

/* Construct the exact named corepresentation bundle list accepted by
 * `aim_kr_gasscf_from_geometry`. Identity fields should be copied from one
 * catalog created for the same geometry/spec. At least one request must have
 * positive raw weight. The returned state spec owns all identity strings and
 * expands each bundle to an equal-weight root family. */
AIM_API int32_t aim_kr_gasscf_corepresentation_spec_create(
    size_t n_corepresentations,
    const aim_kr_gasscf_corepresentation_request *corepresentations,
    aim_gasscf_ensemble_spec **states_out);

typedef struct aim_kr_gasscf_certificate {
    int32_t n_atoms;
    int32_t n_ao;
    int32_t n_primitives;
    int32_t overlap_rank;
    int32_t n_spinors;
    int32_t n_kramers_pairs;
    int32_t fixed_projector_rank;
    int32_t kinetic_balance;
    int32_t normalization_verified;
    int32_t finite_nucleus_mode;
    int32_t n_geometry_operations;   /* Geometry operations before testing spinor closure. */
    int32_t n_spatial_operations;    /* Certified span operations, equal to n_geometry_operations. */
    int32_t symmetry_scope;          /* enum aim_kr_gasscf_symmetry_scope */
    int32_t n_double_group_elements;
    double c_light;
    double overlap_cutoff;
    double overlap_min_retained;
    double overlap_max;
    double negative_energy_max_ha;
    double positive_energy_min_ha;
    double spectral_gap_ha;
    double spectral_gap_lower_bound_ha;
    double maximum_eigen_residual_ha;
    double maximum_eigen_orthogonality_defect;
    double spinor_overlap_defect;
    double one_body_parity_defect_ha;
    double symmetry_leakage;
    char basis_name[32];
    char nuclear_model[32];
    char projector_convention[64];
    char one_body_operator[64];
    char spatial_group[16];          /* Finite group actually tested. */
} aim_kr_gasscf_certificate;

typedef struct aim_kr_gasscf_report {
    aim_gasscf_ensemble_report ensemble;
    int32_t n_spinors;
    int32_t n_kramers_pairs;
    int32_t n_determinants;
    int32_t n_geometry_operations;   /* Zero if detection was unavailable. */
    int32_t n_certified_spatial_operations;
    int32_t symmetry_scope;          /* enum aim_kr_gasscf_symmetry_scope */
    int32_t n_double_group_elements;
    int32_t operator_kind;
    int32_t kinetic_balance;
    int32_t normalization_verified;
    double overlap_defect;
    double time_reversal_defect;
    double joint_gradient_norm;
    double ci_stiefel_residual_norm;
    double zero_weight_root_residual_norm;
    double accepted_trust_radius;
    double regularization_shift;
    char spatial_group[16];
    char detail[200];
} aim_kr_gasscf_report;

typedef struct aim_kr_gasscf_response_report {
    int32_t status;
    int32_t n_orbital_coordinates;
    int32_t n_ci_tangents;
    int32_t n_zero_weight_cp_roots;
    int32_t full_double_group_preserved; /* 1 if dh/dg commute with the certified finite double group */
    size_t orbital_generator_count; /* n_spinors squared */
    size_t ci_coefficient_count;    /* n_determinants times n_states */
    double gradient_rhs_norm;
    double linear_residual_norm;
    double zero_root_linear_response_residual_norm;
    double electronic_energy_derivative_hartree;
    char detail[200];
} aim_kr_gasscf_response_report;

typedef struct aim_kr_gasscf_root_certificate {
    int32_t has_resolved_sector_ordinal;
    int64_t resolved_sector_ordinal; /* ordinary rank in full fixed-GAS CI space; corep rank in its exact block */
    int32_t has_cutoff_gap;           /* global cutoff gap is reported for ordinary full-space root bundles */
    double cutoff_gap_hartree;        /* ordinary full-spectrum gap to the first excluded determinant-space root */
    double eigenvalue_hartree;
    double eigen_residual_norm_hartree;
    double root_follow_overlap;       /* overlap with the accepted pre-certification root */
} aim_kr_gasscf_root_certificate;

/* A primitive in the native four-component restricted-kinetic-balance basis.
 * Coefficients are returned as [primitive][L-alpha,L-beta,S-alpha,S-beta][spinor]. */
typedef struct aim_kr_spinor_primitive {
    double center[3];
    double exponent;
    double weight;
    int32_t powers[3];
} aim_kr_spinor_primitive;

/* Experimental preview for 0.0.5. The request order is the solver-root order.
 * Ordinary state specs select consecutive zero-based roots from the complete
 * fixed-GAS CI spectrum. `aim_kr_gasscf_corepresentation_spec_create` instead
 * expands each exact catalog identity to a complete T-compatible bundle and
 * selects the requested isolated ordinal inside that finite double-group
 * isotypic block. These two request forms cannot be mixed. Both are tracked
 * through the joint orbital/CI optimization; a final nonmutating spectrum
 * check validates residuals, exact group representation and the equal-weight
 * bundle projector. Exact zero-weight roots are carried by analytic projected
 * CP response coupled to each orbital/CI proposal. It retains caller IDs,
 * weights and the selected flag. A nonconverged but finite last state is
 * returned only when `accept_unconverged` is nonzero. State RDMs remain complex
 * and are available through the result's `aim_rdm_archive`; the weighted
 * ensemble RDM is separate. Finite double-group labels do not imply continuous
 * atomic J/Omega resolution. This relativistic coupled solver remains outside
 * the 0.0.4 solver qualification. */
AIM_API aim_kr_gasscf_result *aim_kr_gasscf_from_geometry(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz_bohr,
    const aim_kr_gasscf_spec *spec,
    const aim_gasscf_ensemble_spec *states,
    aim_kr_gasscf_report *report_out);
AIM_API void aim_kr_gasscf_result_destroy(aim_kr_gasscf_result *result);
AIM_API size_t aim_kr_gasscf_result_state_count(const aim_kr_gasscf_result *result);
/* Corepresentation request identity and member range are stable until result
 * destruction. Ordinary unlabelled KR requests have count zero and state
 * lookup returns -1. */
AIM_API size_t aim_kr_gasscf_result_corepresentation_count(const aim_kr_gasscf_result *result);
AIM_API int32_t aim_kr_gasscf_result_corepresentation_request(
    const aim_kr_gasscf_result *result,
    size_t corepresentation_index,
    aim_kr_gasscf_corepresentation_request *request_out);
AIM_API int32_t aim_kr_gasscf_result_corepresentation_state_range(
    const aim_kr_gasscf_result *result,
    size_t corepresentation_index,
    size_t *first_state_out,
    size_t *state_count_out);
AIM_API int32_t aim_kr_gasscf_result_state_corepresentation_index(
    const aim_kr_gasscf_result *result,
    size_t state_index);
AIM_API int32_t aim_kr_gasscf_result_state_info(
    const aim_kr_gasscf_result *result,
    size_t index,
    aim_gasscf_ensemble_state_info *info_out);
AIM_API int32_t aim_kr_gasscf_result_root_certificate(
    const aim_kr_gasscf_result *result,
    size_t index,
    aim_kr_gasscf_root_certificate *certificate_out);
AIM_API int32_t aim_kr_gasscf_result_state_request(
    const aim_kr_gasscf_result *result,
    size_t index,
    aim_gasscf_state_request *request_out);
AIM_API int32_t aim_kr_gasscf_result_report(
    const aim_kr_gasscf_result *result,
    aim_kr_gasscf_report *report_out);
AIM_API int32_t aim_kr_gasscf_result_certificate(
    const aim_kr_gasscf_result *result,
    aim_kr_gasscf_certificate *certificate_out);
/* Copy the exact time-reversal partner and phase map for the solved CI roots.
 * Capacity must be at least the requested state count. */
AIM_API int32_t aim_kr_gasscf_result_copy_state_time_reverse_map(
    const aim_kr_gasscf_result *result,
    size_t capacity,
    int32_t *partner_out,
    double *phase_real_out,
    double *phase_imag_out);
/* Solve the analytic coupled orbital/CI response to supplied operator
 * derivatives in the fixed native positive-energy spinor span. dh/dlambda and
 * dg/dlambda are split-complex tensors in native spinor basis order, with
 * dg[p,r,q,s] antisymmetrized. This path requires a converged KR result and a
 * T-even perturbation. It detects covariance under the certified full finite
 * group and reports whether it used the commutant tangent or the full
 * Kramers-compatible tangent. It refuses T-odd perturbations, singular tangent
 * Hessians and unresolved degenerate zero-root mixing. The report separates
 * the weighted Hessian residual from the analytic zero-root CP residual. It
 * does not include dP+/dlambda, basis, metric,
 * or nuclear-geometry derivatives. On success, orbital_generator is the
 * anti-Hermitian dK/dlambda matrix [p,q] in the optimized spinor basis and
 * ci_response is dC/dlambda [determinant,root]. Required output counts are
 * written to report_out before an insufficient-capacity AIM_ERR_RANGE. */
AIM_API int32_t aim_kr_gasscf_result_operator_response(
    const aim_kr_gasscf_result *result,
    const double *dh_real_native,
    const double *dh_imag_native,
    const double *dg_real_native,
    const double *dg_imag_native,
    double response_tolerance,
    size_t orbital_capacity,
    double *orbital_generator_real_out,
    double *orbital_generator_imag_out,
    size_t ci_capacity,
    double *ci_response_real_out,
    double *ci_response_imag_out,
    aim_kr_gasscf_response_report *report_out);
/* Borrowed immutable archive containing every accepted and solved request
 * with its complex state-specific 1-/2-RDM records. */
AIM_API const aim_rdm_archive *aim_kr_gasscf_result_rdm_archive(
    const aim_kr_gasscf_result *result);
/* Copy the ensemble-averaged canonical spinor RDM. rank is 1 or 2; values are
 * split real/imaginary in row-major Gamma1[p,q] or Gamma2[p,r,q,s] order. The
 * required count is returned even when capacity is too small (AIM_ERR_RANGE). */
AIM_API int32_t aim_kr_gasscf_result_copy_ensemble_rdm(
    const aim_kr_gasscf_result *result,
    int32_t rank,
    size_t capacity,
    double *real_out,
    double *imag_out,
    size_t *value_count_out);
/* Copy the exact optimized native spinor basis and its Kramers map. Query
 * dimensions first via the certificate (including n_primitives);
 * insufficient capacity returns AIM_ERR_RANGE without writing. */
AIM_API int32_t aim_kr_gasscf_result_copy_spinor_basis(
    const aim_kr_gasscf_result *result,
    size_t atom_capacity,
    double *nuclear_charges_out,
    double *nuclear_zeta_out,
    double *atom_xyz_bohr_out,
    size_t primitive_capacity,
    aim_kr_spinor_primitive *primitives_out,
    size_t coefficient_capacity,
    double *coefficient_real_out,
    double *coefficient_imag_out,
    size_t spinor_capacity,
    int32_t *time_reverse_partner_out,
    double *time_reverse_phase_real_out,
    double *time_reverse_phase_imag_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_KR_GASSCF_H */

/* include/aim/atomic.h */
/*
 * aim/atomic.h — Field-free atomic CI in complete spherical shells
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_ATOMIC_H
#define AIM_ATOMIC_H


#ifdef __cplusplus
extern "C" {
#endif

/* Dense finite-basis control. Above either limit the solve refuses the
 * entire request. No shells, determinants or multiplet members are cut. */
#define AIM_ATOMIC_CI_MAX_SPATIAL 32
#define AIM_ATOMIC_CI_MAX_DETERMINANTS 512

typedef struct aim_atomic_ci_config {
    int32_t atomic_number, n_electrons;
    /* Nuclear motion is clamped by default (mass_number = 0 and nuclear_mass_me = 0).
     * A positive isotope mass number resolves a bare nuclear mass from AIM's isotope table.
     * A positive explicit mass in electron masses takes precedence and is recorded as explicit input. */
    int32_t mass_number;
    double nuclear_mass_me;
    /* Choose one input. A nonempty embedded FCI basis name, or explicit
     * complete spherical shells on the atom at the origin. For explicit
     * shells supply one contraction per shell on normalized primitives,
     * concatenated in shell order. Exponents in inverse square bohr. */
    const char *basis_name;
    int32_t n_shells, n_primitives;
    const int32_t *shell_l, *shell_nprim;
    const double *prim_exponents, *prim_coeffs;
    /* Zero selects full CI. Otherwise partition ALL spatial orbitals, in
     * input shell order after symmetric radial orthonormalization by l.
     * Each group ends at a shell boundary. Inclusive electron counts are
     * cumulative through that group. The last includes n_electrons. */
    int32_t n_gas;
    const int32_t *gas_norb, *cum_min, *cum_max;
} aim_atomic_ci_config;

enum aim_atomic_operator_kind {
    AIM_ATOMIC_OPERATOR_ELECTRIC = 1,
    AIM_ATOMIC_OPERATOR_MAGNETIC = 2,
    AIM_ATOMIC_OPERATOR_POSITION = 3
};

/* One state in the native solver's exact field-free result. `two_j == -1`
 * selects LS labels (`l >= 0`, `two_s >= 0`); Jπ labels use `l == two_s == -1`
 * and `two_j >= 0`. `member_index` follows the canonical order used by the
 * atomic angular projector: LS has increasing M_L with M_S fastest; Jπ has
 * increasing M_J. State and multiplet IDs are stable, nonnegative solver IDs. */
typedef struct aim_atomic_spectrum_state {
    int64_t state_id;
    int64_t multiplet_id;
    int32_t member_index;
    int32_t l;
    int32_t two_s;
    int32_t two_j;
    int32_t parity;
    int32_t solved;
    int32_t converged;
    double energy_hartree;
    double recoil_kinetic_hartree;          /* <sum_i p_i^2/(2 M)>; zero for clamped nuclei */
    double recoil_mass_polarization_hartree;/* <sum_{i<j} p_i dot p_j/M>; zero for clamped nuclei */
} aim_atomic_spectrum_state;

/* A one-body spherical tensor component in the same orthonormal basis as the
 * transition 1-RDM. Matrices are row-major and use
 * <p|T^rank_q|r> in `real_matrix + i*imag_matrix`. All components sharing an
 * operator_id must have identical kind, rank, parity, units, normalization,
 * coordinate_frame, basis_id and n_basis, and must provide each q=-rank..rank
 * exactly once. Electric rank 1
 * and odd parity is length-form E1; magnetic rank 1 and even parity is M1.
 * `normalization` and `coordinate_frame` identify the spherical and origin
 * conventions. Position kind is used for scalar r^2 and rank-2 position moments.
 * Other supported ranks are retained as lines but do not receive
 * E1 oscillator strengths or rank-1 SOS response values. */
typedef struct aim_atomic_operator_component {
    const char *operator_id;
    int32_t kind;                     /* enum aim_atomic_operator_kind */
    int32_t rank;                     /* 0, 1 or 2 */
    int32_t q;                        /* -rank through +rank */
    int32_t parity;                   /* +1 or -1 */
    const char *units;                /* nonempty operator-unit token */
    const char *normalization;        /* nonempty tensor-convention token */
    const char *coordinate_frame;     /* nonempty operator-origin/frame token */
    const char *basis_id;             /* exact RDM basis ID */
    uint64_t n_basis;
    const double *real_matrix;        /* n_basis * n_basis */
    const double *imag_matrix;        /* optional; NULL means zero */
} aim_atomic_operator_component;

typedef struct aim_atomic_ci_data aim_atomic_ci_data;
typedef struct aim_atomic_ci_result {
    int32_t atomic_number, n_electrons, n_spin_orbitals, n_det;
    int32_t n_states, n_multiplets, gas_restricted, complete_roots;
    int32_t mass_number;              /* requested isotope; 0 for clamped or mass-only input */
    double nuclear_mass_me;           /* 0 for the clamped point-nucleus model */
    double nuclear_mass_uncertainty_me;
    double nuclear_mass_systematic_rms_me; /* binding-model RMS diagnostic; may be NAN outside fit range */
    double atomic_mass_u;                  /* AME2020 source record; NAN for explicit/clamped input */
    double atomic_mass_uncertainty_u;
    double electron_binding_ha;
    double electron_binding_model_rms_ha;
    const char *nuclear_mass_source;  /* clamped_point_nucleus, explicit_input, or isotope-table source */
    uint32_t nuclear_mass_flags;      /* isotope-table qualification flags; zero for explicit/clamped */
    uint64_t full_dimension; /* parent unrestricted finite-space dimension */
    const char *hamiltonian;
    aim_wfn_basis_shells basis;
    int32_t n_gas;
    const int32_t *gas_norb, *cum_min, *cum_max;
    double overlap_min_ratio, overlap_defect;
    double scalar_defect, reconstruction_defect, identity_defect;
    const char *basis_id; /* archive-local orthonormal complex LS spin orbitals */
    const aim_atomic_spectrum_state *state; /* [n_states] increasing E, multiplets intact */
    aim_atomic_operator_component e1[3]; /* electronic length -r, q=-1,0,+1 in that order */
    aim_atomic_operator_component m1[3]; /* electronic -mu_B(L + g_e S), q=-1,0,+1; unavailable for finite mass */
    aim_atomic_operator_component r2[6]; /* position_r2_scalar, then position_r2_quadrupole q=-2..+2 */
    const char *m1_status; /* clamped_electronic_relative or finite_mass_magnetic_operator_unsupported */
    aim_atomic_ci_data *data;   /* private ownership, do not copy the result */
} aim_atomic_ci_result;

/* Field-free nonrelativistic point-nucleus Hamiltonian. The default (zero mass inputs) is the
 * existing clamped-nucleus Coulomb operator. A finite nuclear_mass_me uses the exact separated
 * center-of-mass recoil terms, including the analytic momentum-pair operator, in electron-mass units.
 * An isotope mass number is resolved through aim_nuclear_mass_lookup. This is a spin-free isotope
 * model; it does not add hyperfine, nuclear-size, relativistic or QED operators. E1 is the electronic
 * -r operator relative to the point nucleus. M1 is available only for the clamped electronic model;
 * finite-mass magnetic center-of-mass and gauge terms are not supplied. The r^2 tensors are electronic
 * position moments relative to the nucleus for either Hamiltonian.
 * All M_L and M_S sectors. GAS-CI solves the chosen fixed-orbital space.
 * Zero-initialize out. Borrowed views live until aim_atomic_ci_result_free. */
AIM_API int32_t aim_run_atomic_ci(
    aim_ctx *ctx, const aim_atomic_ci_config *config, aim_atomic_ci_result *out);
AIM_API void aim_atomic_ci_result_free(aim_atomic_ci_result *result);

/* Fill one ordered transition 1-RDM without constructing an archive. The
 * matrices are row-major with values <bra|a^dagger_p a_q|ket> at p*n+q;
 * imag_values stores the signed imaginary part in that convention. Each
 * caller buffer must hold `value_capacity` doubles, and capacity must be at
 * least n_spin_orbitals squared; the buffers must not overlap. On success,
 * out has `transition`, `particle_number`, `full`, and `complex_spin_orbital`
 * metadata and borrows these buffers plus result-owned/static metadata. The
 * view remains valid until the result is freed or either buffer is reused. An
 * unknown state ID returns AIM_ERR_ARG and insufficient capacity returns
 * AIM_ERR_RANGE; these refusals leave buffers and out untouched. */
AIM_API int32_t aim_atomic_ci_transition_rdm(
    const aim_atomic_ci_result *result, int64_t bra_state_id, int64_t ket_state_id,
    size_t value_capacity, double *real_values, double *imag_values, aim_rdm_record *out);

/* Export all ordered pairs of the indicated state IDs, or all states for
 * n_ids=0 and ids=NULL. Every record is <bra|a^dagger_p a_q|ket>. The
 * archive owns a copy of the spin-AO to complex LS orbital map. A subset
 * retains the complete state catalog. Destroy with aim_rdm_archive_destroy.
 * Storage grows quadratically in n_ids and in n_spin_orbitals. */
AIM_API int32_t aim_atomic_ci_archive(
    const aim_atomic_ci_result *result, int32_t n_ids, const int64_t *ids, aim_rdm_archive **out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_ATOMIC_H */

/* include/aim/atomic_spectrum.h */
/*
 * aim/atomic_spectrum.h — State-resolved atomic lines and sum-over-states response
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_ATOMIC_SPECTRUM_H
#define AIM_ATOMIC_SPECTRUM_H


#ifdef __cplusplus
extern "C" {
#endif

typedef struct aim_atomic_spectrum aim_atomic_spectrum;

/* Output line records are retained to support repeated response queries; the
 * builder refuses a result whose allocated transition table would exceed this
 * bound. Pair RDMs are streamed independently of this storage. */
#define AIM_ATOMIC_SPECTRUM_MAX_TRANSITION_STORAGE_BYTES (256u * 1024u * 1024u)

/* Optional on-demand source for a single exact ordered transition 1-RDM.
 * `record_out` and its arrays are borrowed until the callback's next call;
 * the spectrum builder contracts the tensor immediately and retains only the
 * resulting operator matrix elements. */
typedef int32_t (*aim_atomic_transition_rdm_provider)(
    void *user_data,
    int64_t bra_state_id,
    int64_t ket_state_id,
    const char *density_kind,
    const char *basis_id,
    aim_rdm_record *record_out);

enum aim_atomic_state_space_kind {
    AIM_ATOMIC_STATE_SPACE_INCOMPLETE_ROOTS = 0,
    AIM_ATOMIC_STATE_SPACE_COMPLETE_FCI = 1,
    AIM_ATOMIC_STATE_SPACE_COMPLETE_ACTIVE = 2
};

typedef struct aim_atomic_spectrum_spec {
    const aim_atomic_spectrum_state *states;
    size_t n_states;
    const aim_rdm_archive *rdm_archive; /* supply exactly one of archive or provider */
    aim_atomic_transition_rdm_provider transition_rdm_provider;
    void *transition_rdm_user_data;
    const aim_gasscf_ensemble_result *ensemble_result; /* optional exact identity cross-check */
    const char *transition_density_kind; /* exact token; native atomic solver uses "transition" */
    const aim_atomic_operator_component *operator_components;
    size_t n_operator_components;
    /* Exact atomic-driver convention: r2[0] is r^2 (rank 0, q=0), and
     * r2[1..5] are [r tensor r]^(2)_q (Condon–Shortley, q=-2..2). */
    const aim_atomic_operator_component *position_moment_components;
    size_t n_position_moment_components;
    int32_t position_moments_exact; /* 1 only for exact one-body r_i r_j matrices */
    const int64_t *initial_multiplet_ids; /* optional source filter; NULL/zero builds all initial multiplets */
    size_t n_initial_multiplets;
    int32_t state_space_kind;         /* enum aim_atomic_state_space_kind */
    uint64_t solver_state_space_dimension;
    int32_t field_free;               /* must be 1 for atomic LS/Jπ selection rules */
    int32_t transition_rdms_exact;    /* 1 only for exact state-pair CI/GAS 1-RDMs */
    int32_t operator_matrices_exact;  /* 1 only for exact declared one-body matrix elements */
    double energy_tolerance_hartree;  /* multiplet degeneracy and state-energy agreement */
    double operator_tolerance;        /* tensor Hermiticity and transition reciprocity */
    const char *solver_id;
    const char *method_id;
    const char *hamiltonian_id;
    const char *basis_id;
} aim_atomic_spectrum_spec;

/* A state-pair record preserves complex spherical components. Component index
 * zero is q=-rank. `line_strength` sums |<final|T_q|initial>|^2 over q for this
 * ordered state pair. E1 oscillator strengths are signed with the energy
 * difference when the electric operator uses e_bohr; a multiplet line is the
 * arithmetic mean over initial members and sum over final members. */
typedef struct aim_atomic_transition_info {
    int64_t initial_state_id;
    int64_t final_state_id;
    int64_t initial_multiplet_id;
    int64_t final_multiplet_id;
    size_t operator_index;
    int32_t rank;
    size_t n_components;
    double delta_energy_hartree;
    double matrix_element_real[5];
    double matrix_element_imag[5];
    double line_strength;
    int32_t has_oscillator_strength;
    double oscillator_strength;
} aim_atomic_transition_info;

typedef struct aim_atomic_multiplet_line_info {
    int64_t initial_multiplet_id;
    int64_t final_multiplet_id;
    size_t operator_index;
    size_t n_state_pairs;
    double delta_energy_hartree;
    double line_strength;             /* sum over final, average over initial members */
    int32_t has_oscillator_strength;
    double oscillator_strength;       /* same multiplet averaging convention */
} aim_atomic_multiplet_line_info;

typedef struct aim_atomic_operator_info {
    const char *operator_id;          /* borrowed until spectrum destruction */
    const char *units;                /* borrowed until spectrum destruction */
    const char *basis_id;             /* borrowed until spectrum destruction */
    int32_t kind;
    int32_t rank;
    int32_t parity;
    uint64_t n_basis;
} aim_atomic_operator_info;

typedef struct aim_atomic_spectrum_report {
    int32_t state_space_kind;
    int32_t state_space_complete;      /* complete only within the declared finite FCI/GAS space */
    size_t n_states;
    size_t n_multiplets;
    size_t n_operators;
    size_t n_transitions;
    size_t n_initial_multiplets;
    const int64_t *initial_multiplet_ids; /* borrowed; NULL/zero means all initial multiplets */
    uint64_t solver_state_space_dimension;
    uint64_t pair_rdm_workspace_bytes; /* two split real/imag arrays for the largest operator basis */
    uint64_t transition_storage_bytes; /* allocated capacity for retained state-resolved line records */
    const char *solver_id;            /* borrowed until spectrum destruction */
    const char *method_id;            /* borrowed until spectrum destruction */
    const char *hamiltonian_id;       /* borrowed until spectrum destruction */
    const char *basis_id;             /* borrowed until spectrum destruction */
    const char *rdm_basis_scope;      /* borrowed; `full` or `active_space` */
    int32_t has_native_atomic_provenance;
    int32_t atomic_number;
    int32_t n_electrons;
    int32_t mass_number;
    double nuclear_mass_me;
    double nuclear_mass_uncertainty_me;
    double nuclear_mass_systematic_rms_me;
    uint32_t nuclear_mass_flags;
    const char *nuclear_mass_source;  /* borrowed; NULL for caller-supplied spectrum */
    int32_t n_spin_orbitals;
    int32_t n_determinants;
    int32_t gas_restricted;
    int32_t n_gas;
    const int32_t *gas_norb;           /* borrowed; [n_gas] */
    const int32_t *gas_cum_min;        /* borrowed; [n_gas] */
    const int32_t *gas_cum_max;        /* borrowed; [n_gas] */
    uint64_t parent_fci_dimension;
    double overlap_min_ratio;
    double overlap_defect;
    double scalar_defect;
    double reconstruction_defect;
    double identity_defect;
    int32_t has_basis_descriptor;
    aim_wfn_basis_shells basis;        /* owned by spectrum, array views borrowed */
} aim_atomic_spectrum_report;

typedef struct aim_atomic_response_report {
    int64_t initial_multiplet_id;
    size_t operator_index;
    double frequency_hartree;
    double response;                  /* isotropic trace(response tensor)/3 */
    double paramagnetic_response;     /* SOS contribution in reported response units */
    double paramagnetic_response_imag;
    double diamagnetic_response;      /* M1 A^2 contribution; zero for E1 */
    double response_imag;
    /* Row-major Cartesian x,y,z tensor; imaginary part is retained for
     * undamped non-time-reversal-symmetric response. */
    double paramagnetic_tensor_real[9];
    double paramagnetic_tensor_imag[9];
    double diamagnetic_tensor[9];
    double response_tensor_real[9];
    double response_tensor_imag[9];
    const char *response_units;       /* borrowed static token */
    const char *hamiltonian_id;       /* borrowed until spectrum destruction */
    const char *nuclear_mass_scope;   /* borrowed static token identifying the native nuclear-motion model */
    int32_t has_diamagnetic_term;
    int32_t has_electron_g_factor;
    double electron_g_factor;
    int32_t finite_mass_magnetic_corrections_available;
    size_t n_terms;
    int32_t state_space_kind;
    int32_t complete_within_declared_space;
} aim_atomic_response_report;

/* Build state-resolved transition moments from exact ordered transition 1-RDMs
 * in `rdm_archive` or from the on-demand provider. The selected source must
 * return a rank-1 record for every
 * angular-allowed ordered state pair and operator basis, keyed by
 * (bra=final, ket=initial, transition_density_kind). Missing allowed data are
 * refused; angularly forbidden pairs do not require an RDM. The complete-state
 * scope is trusted only when its declared solver-space dimension equals the
 * number of explicitly supplied, solved state components. */
AIM_API int32_t aim_atomic_spectrum_build(
    const aim_atomic_spectrum_spec *spec,
    aim_atomic_spectrum **spectrum_out);
/* Convenience path for the native field-free atomic CI solver. It streams one
 * exact ordered transition 1-RDM at a time from the solver, then consumes its
 * state catalog and exact operator tensors. Only one pair's split real and
 * imaginary RDM matrices are resident; the spectrum retains state-resolved
 * operator matrix elements. */
AIM_API int32_t aim_atomic_spectrum_build_ci(
    const aim_atomic_ci_result *ci_result,
    double energy_tolerance_hartree,
    double operator_tolerance,
    aim_atomic_spectrum **spectrum_out);
AIM_API void aim_atomic_spectrum_destroy(aim_atomic_spectrum *spectrum);
AIM_API int32_t aim_atomic_spectrum_get_report(
    const aim_atomic_spectrum *spectrum,
    aim_atomic_spectrum_report *report_out);
AIM_API int32_t aim_atomic_spectrum_operator_info(
    const aim_atomic_spectrum *spectrum,
    size_t operator_index,
    aim_atomic_operator_info *info_out);
AIM_API int32_t aim_atomic_spectrum_state_info(
    const aim_atomic_spectrum *spectrum,
    size_t state_index,
    aim_atomic_spectrum_state *state_out);
AIM_API int32_t aim_atomic_spectrum_transition_info(
    const aim_atomic_spectrum *spectrum,
    size_t transition_index,
    aim_atomic_transition_info *info_out);
AIM_API int32_t aim_atomic_spectrum_multiplet_line_info(
    const aim_atomic_spectrum *spectrum,
    int64_t initial_multiplet_id,
    int64_t final_multiplet_id,
    size_t operator_index,
    aim_atomic_multiplet_line_info *info_out);

/* Undamped retarded rank-1 response tensor for perturbations proportional to
 * exp(-i omega t), averaged over every member of the initial atomic multiplet.
 * For M_a=<f|O_a|i> and P_ab=conj(M_a) M_b, each nonresonant transition
 * contributes [2*Delta*Re(P_ab) + i*2*omega*Im(P_ab)] /
 * [N_i*(Delta^2-omega^2)] to the tensor, where N_i is the initial multiplet
 * size. It refuses incomplete roots and resonant transitions.
 * Static M1 response also refuses a nonzero transition inside a degenerate
 * manifold because no temperature or field-selected state was specified.
 * M1 components use the standard Condon–Shortley spherical vector convention
 * and the electronic moment is `-mu_B (L + g_e S)`. E1 is length-form electric
 * polarizability. For the exact nonrelativistic
 * electronic M1 operator, the result includes the minimal-coupling A^2
 * diamagnetic tensor reconstructed from exact r^2 and rank-2 position moments.
 * M1 requires those exact position matrices; finite-mass and relativistic
 * magnetic corrections are outside this API. */
AIM_API int32_t aim_atomic_spectrum_response(
    const aim_atomic_spectrum *spectrum,
    int64_t initial_multiplet_id,
    size_t operator_index,
    double frequency_hartree,
    double resonance_tolerance,
    aim_atomic_response_report *report_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_ATOMIC_SPECTRUM_H */


#ifdef AIM_ENABLE_LEGACY_LITERATURE
/* include/aim/legacy.h */
/*
 * aim/legacy.h — Quarantined Legacy Literature Comparison Wall & Generous Reconciliations
 *
 * Isolates historical regional-virial energy estimates, Oviedo pairwise IQA splits,
 * Shahbazian's multicomponent MC-IQA split, and Keith-Bader origin-dependent
 * response/dipole decompositions strictly behind AIM_ENABLE_LEGACY_LITERATURE and
 * explicit caller opt-in.
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_LEGACY_H
#define AIM_LEGACY_H


#ifdef AIM_ENABLE_LEGACY_LITERATURE

#ifdef __cplusplus
extern "C" {
#endif

enum aim_legacy_wall_bits {
    AIM_LEGACY_WALL_BADER_VIRIAL   = 1,
    AIM_LEGACY_WALL_OVIEDO_IQA     = 2,
    AIM_LEGACY_WALL_KEITH_RESPONSE = 4,
    AIM_LEGACY_WALL_MC_IQA         = 8,
    AIM_LEGACY_WALL_ALL            = 15
};

/* ========================================================================================================================
 * Shahbazian's MC-IQA (S. Shahbazian, arXiv:2611.23159, a preprint of 2026 on the multicomponent theory of atoms in molecules,
 * Section 3.3, Eqs. 13-18): the real-space dissection of the one- and two-particle terms of the nonrelativistic multicomponent Coulomb
 * Hamiltonian over the zero-flux basins of Gamma^(M) = sum_k (m_e / m_k) rho_k, which is AIM's Gamma_MC. The basins are the ones
 * AIM's own multicomponent partition uses (the Biegler-Koenig flow of aim_mc_integrate_basins); no basin is recomputed in a
 * different way. Nothing here is a prediction of AIM; it exists so that the literature scheme can be compared with the basin
 * interaction energies of the same state on the same basins.
 *
 *   E = sum_p E_intra(p) + sum_p sum_{q != p} E_inter(p, q),
 *   E_intra(p) = T(p) + V_ext(p, p) + V_nn(p, p) + V_int^cl(p, p) + V_int^xc(p, p),
 *   E_inter(p, q) = V_elec(p, q) + V_int^xc(p, q),   V_elec = V_ext + V_nn + V_int^cl,
 *
 * with the sector integrals stored directed in sector_V_cl_ha / sector_V_xc_ha (the first component of each sector in basin p,
 * the second in basin q), and inter-component (k != l) contributions symmetrized into pairs[p, q].V_{cl,xc}_inter_component_ha
 * as 0.5 * (M[p, q] + M[q, p]) so that E_inter(p, q) and E_inter_row_ha(p) are invariant under species permutation:
 *   T(p) = sum_k (-1 / 2 m_k) int_p nabla^2 rho^(1)_k(r', r)|_{r' = r}                        (the Laplacian form, Eq. 13)
 *   V_ext(p, q) = sum_k q_k sum_{C in q} Z_C int_p rho_k(r) / |r - R_C|                      (classical point charges C)
 *   V_int^cl(p, q) = (1/2) sum_k q_k^2 int_p int_q rho_k rho_k / r + sum_{k<l} q_k q_l int_p int_q rho_k rho_l / r
 *   V_int^xc(p, q) = (1/2) sum_k q_k^2 int_p int_q rho_xc,k / r + sum_{k<l} q_k q_l int_p int_q rho_c,kl / r
 *
 * rho^(2)_kk = (1/2)(rho_k rho_k + rho_xc,k) and rho^(2)_kl = rho_k rho_l + rho_c,kl are exact identities that define the
 * exchange-correlation and the correlation parts of the pair density the state has: the comparator takes the pair
 * densities from the state (the attached electron-species and species-species pair tensors, the exchange of the occupied
 * orbitals of a determinant of electrons) and never assumes that a component is a fermion. A Hartree product of distinguishable
 * nuclei has rho_c,kl = 0 and no same-component exchange between its one-particle species; it is taken as such only when the
 * caller declares it (declare_hartree_product), and the report says so per sector. A state of one particle of a species has
 * rho^(2)_kk = 0, so that rho_xc,k = -rho_k rho_k removes its own Coulomb self-interaction.
 *
 * The six differences from AIM's basin interaction energies (CONVENTIONS.md, the legacy-comparator entry): (1) the
 * interactions are six-dimensional pair integrals over two basins here, local three-dimensional field-energy densities in
 * BIE: the totals agree, the basin-by-basin rows need not; (2) Coulomb only: no Gaunt or Breit channel, no J^0; (3) a
 * species-resolved kinetic energy depends on its form (the Laplacian form here, the gradient form of AIM), only the sum over
 * the species is the same on a Gamma_MC basin; (4) statistics: the source assumes fermions; (5) a body frame on a named
 * slice, no joint-manifold search; (6) the CT-reorganization energy needs free-component references, BIE needs none.
 *
 * The reconciliation with AIM's canonical partition is by exact sum closure. aim_mc_integrate_bie (punctured_maxwell_mc_field,
 * CONVENTIONS.md, Section 3) runs on the same attractors, and its row E_bie of each basin stands beside the effective energy
 * E_eff(p) = E_intra(p) + (1/2) sum_{q != p} (E_inter(p, q) + E_inter(q, p)) that MC-IQA assigns it. E_eff locates the potential
 * energy of every pair at the particles, u_pot = (1/2)(sigma_a phi_b + sigma_b phi_a); the canonical row locates it as the field
 * energy u_field = (1/4 pi) E_a . E_b (or (1/8 pi) E_k^2 + (1/8 pi) sum_nu lambda_nu^k E[g_nu^k]^2 for same-species k == l
 * sectors). Since u_field - u_pot = (1/8 pi) nabla^2 (phi_k phi_l) for distinct k < l and (1/16 pi) nabla^2 (phi_k^2 +
 * sum_nu lambda_nu^k phi[g_nu^k]^2) for same-species k == l, E_eff(p) - E_bie(p) is minus the outward surface flux of the
 * corresponding gradient summed over all pairs through the zero-flux surface of the basin (the surface term of
 * aim_legacy_reconcile_oviedo for one component). Under localized L^1 decay and an exhaustive partition as R -> infinity,
 * its sum over the basins vanishes: both rows add up to the energy of the state. Each total is reported against the analytic
 * energy of the state with its own residual, raw (the six-dimensional sums are as good as the cloud's quadrature, the field
 * route as its cubature), and no row is ever replaced by the other: when the canonical route refuses the state or leaves any
 * basin unconverged, its columns are NaN and bie_status_code holds its status code.
 *
 * A relativistic state (a Dirac density J^0, Gamma_MC^rel = sum_s (m_e / m_s) J_s^0, a spinor or a declared relativistic
 * Hamiltonian, an electron source that is a callback density) is refused by name: the scheme has no Gaunt or Breit channel and
 * the source does not define a Coulomb dissection of a Dirac state. (Levy-Leblond electrons have the nonrelativistic Coulomb
 * operator and are not refused.)
 * ======================================================================================================================== */
#define AIM_LEGACY_MC_IQA_MAX_COMPONENTS 8   /* the electrons and up to seven quantum species */
#define AIM_LEGACY_MC_IQA_MAX_BASINS     16
#define AIM_LEGACY_MC_IQA_MAX_SECTORS    36  /* pairs k <= l of the components */

enum aim_legacy_mc_iqa_field {
    AIM_LEGACY_MC_IQA_FIELD_GAMMA_MC     = 0, /* sum_s (m_e / m_s) rho_s: the nonrelativistic field */
    AIM_LEGACY_MC_IQA_FIELD_J0           = 1, /* refused: relativistic */
    AIM_LEGACY_MC_IQA_FIELD_GAMMA_MC_REL = 2  /* refused: relativistic */
};

/* Where the pair density of a sector comes from. */
enum aim_legacy_mc_iqa_pair_source {
    AIM_LEGACY_MC_IQA_PAIR_ZERO_BY_COUNT   = 1, /* same-component sector of one particle: rho^(2)_kk = 0, rho_xc,k = -rho_k rho_k */
    AIM_LEGACY_MC_IQA_PAIR_EXACT_TENSOR    = 2, /* the exact pair 2-RDM of the state, as attached to it */
    AIM_LEGACY_MC_IQA_PAIR_HARTREE_PRODUCT = 3, /* declared by the caller: rho_c,kl = 0 (NEO-HF, distinguishable nuclei) */
    AIM_LEGACY_MC_IQA_PAIR_DETERMINANT     = 4  /* same-component exchange of the occupied orbitals of one determinant */
};

typedef struct aim_legacy_mc_iqa_options {
    int32_t field;                        /* enum aim_legacy_mc_iqa_field; the zero default is Gamma_MC */
    const aim_cp_search_options *cp_options;     /* nullable */
    const aim_basin_flow_options *flow_options;  /* the quadrature of the one-body integrals (streamed, not stored); NULL: library defaults */
    const aim_basin_flow_options *pair_flow_options; /* the cloud of the six-dimensional sums (stored); NULL: population tolerance 1e-4 */
    int32_t max_basins;                   /* <= 0: 8, at most AIM_LEGACY_MC_IQA_MAX_BASINS */
    int64_t max_pair_points;              /* cap of the stored cloud; <= 0: 4000000 */
    int32_t declare_hartree_product;      /* 1: a pair sector the state has no tensor for is a Hartree product (rho_c,kl = 0) */
    int32_t n_classical;                  /* classical point charges (clamped nuclei); 0 derives them via aim_mc_bie_classical_charges */
    const double *classical_charge;       /* [n_classical] */
    const double *classical_xyz;          /* [3 n_classical], bohr */
    int32_t multipole_order;              /* of the pair sums: 1 .. 8; <= 0: 5 */
    double  opening_angle;                /* 0 < theta < 1; <= 0: 0.6 */
    int32_t has_reference_energy;         /* 1: reference_energy_ha is the total energy of the state in the host's or the caller's own evaluation */
    double  reference_energy_ha;
    const aim_mc_bie_options *bie_options; /* the canonical basin interaction energies of the same state (aim_mc_integrate_bie), run on the same attractors;
                                            * NULL: its options at an energy budget of 1e-2 hartree and a population budget of 1e-3 electrons, with the Hartree
                                            * product declared as for this comparator */
    int32_t skip_bie;                     /* 1: do not run the canonical route: its columns are NaN and bie_status_code says why */
    int32_t n_bie;                        /* rows of bie_energy_ha: canonical basin energies of the same basins that the caller already has (for one component, the
                                           * rows of aim_integrate_atom_adaptive): reported beside the route's own, used for nothing else */
    const double *bie_energy_ha;
    const char *provenance_program;       /* source program of the state, method, file and its SHA-256: carried to the JSON and the H5 */
    const char *provenance_method;
    const char *provenance_file;
    const char *provenance_sha256;
} aim_legacy_mc_iqa_options;

typedef struct aim_legacy_mc_iqa_component {
    char    symbol[32];
    char    role[16];                     /* "electron" or "quantum_species" */
    double  mass_me, charge, n_particles;
    int32_t statistics_declared;          /* enum aim_mc_stats, as the state declares it */
    char    statistics_used[128];         /* the exchange structure the comparator used for the pairs of this component */
    double  N_sum;                        /* raw population over the basins */
    double  T_laplacian_sum_ha, T_gradient_sum_ha;
    double  T_reference_ha;               /* analytic molecular kinetic energy of the component; NaN when not evaluated */
} aim_legacy_mc_iqa_component;

typedef struct aim_legacy_mc_iqa_sector {
    int32_t k, l;                         /* components; k == l is an intra-component sector */
    int32_t pair_source;                  /* enum aim_legacy_mc_iqa_pair_source */
    char    label[96];
    double  V_cl_ha, V_xc_ha;             /* sum over every ordered basin pair of the directed integrals */
    double  V_reference_ha;               /* analytic molecular value of V_cl + V_xc; NaN when not evaluated */
} aim_legacy_mc_iqa_sector;

typedef struct aim_legacy_mc_iqa_basin {
    int32_t basin_index, atom_index, converged;
    double  attractor_xyz[3];
    double  N[AIM_LEGACY_MC_IQA_MAX_COMPONENTS];                 /* raw population of each component */
    double  T_laplacian[AIM_LEGACY_MC_IQA_MAX_COMPONENTS];       /* -(1/2 m_k) int_p nabla^2 rho_k(r', r)|_{r' = r} */
    double  T_gradient[AIM_LEGACY_MC_IQA_MAX_COMPONENTS];        /* (1 / 2 m_k) sum_i n_i int_p |nabla phi_i|^2 */
    double  T_form_difference[AIM_LEGACY_MC_IQA_MAX_COMPONENTS]; /* T_gradient - T_laplacian = (1 / 4 m_k) oint nabla rho_k . n */
    double  T_laplacian_sum_ha, T_gradient_sum_ha;
    double  T_sum_rule_residual_ha;       /* T_gradient_sum - T_laplacian_sum: zero on a Gamma_MC basin */
    double  V_ext_intra_ha, V_nuclear_intra_ha;
    double  V_cl_intra_component_ha, V_cl_inter_component_ha, V_xc_intra_component_ha, V_xc_inter_component_ha;
    double  E_intra_ha;                   /* with the Laplacian form of the kinetic energy */
    double  E_intra_gradient_form_ha;
    double  E_inter_row_ha;               /* sum over q != p of E_inter(p, q) */
    double  E_effective_ha;               /* E_intra + 1/2 sum_{q != p} (E_inter(p, q) + E_inter(q, p)) */
    double  E_bie_ha;                     /* the canonical basin interaction energy of the same basin (bie_partition of the result); NaN when the route did not run */
    double  E_bie_error_ha;               /* the cubature estimate of that row (it is not a bound; see CONVENTIONS.md, Section 3) */
    int32_t bie_basin_index;              /* the basin of the canonical route that this basin's attractor was matched to, -1 when none */
    double  E_effective_minus_bie_ha;     /* E_effective - E_bie: the surface term of the two assignments of the same energy; the sum over the basins is zero */
    double  E_bie_supplied_ha;            /* the caller's canonical row when one was given, else NaN */
    double  E_effective_minus_bie_supplied_ha; /* E_effective - E_bie_supplied: for one component, AIM's dV_surf of aim_legacy_reconcile_oviedo */
} aim_legacy_mc_iqa_basin;

typedef struct aim_legacy_mc_iqa_pair {
    int32_t p, q;                         /* ordered: the first component of every sector in p, the second in q; p == q holds the same-basin sums */
    double  V_ext_ha, V_nuclear_ha;
    double  V_cl_intra_component_ha, V_cl_inter_component_ha, V_xc_intra_component_ha, V_xc_inter_component_ha;
    double  V_elec_ha;                    /* V_ext + V_nuclear + V_cl_intra + V_cl_inter */
    double  V_xc_ha;                      /* V_xc_intra + V_xc_inter */
    double  E_inter_ha;                   /* V_elec + V_xc: Eq. 18 */
    double  E_inter_symmetric_ha;         /* E_inter(p, q) + E_inter(q, p) */
} aim_legacy_mc_iqa_pair;

typedef struct aim_legacy_mc_iqa_result {
    int32_t status;                       /* AIM_OK, or the status the refusal returned */
    char    refusal_code[96];             /* empty when the comparator ran */
    char    refusal_reason[256];
    int32_t n_basins, n_components, n_sectors, n_classical;
    int32_t field;
    char    selector[32];                 /* "gamma_MC" */
    char    frame[64];
    char    partition_space[48];          /* "gamma_MC_3d_marginal": species basin products, not a joint manifold */
    char    bie_partition[48];            /* "punctured_maxwell_mc_field": the canonical partition of CONVENTIONS.md, Section 3 */
    char    bie_source[256];
    char    bie_status_code[48];          /* empty when the canonical route ran on these basins; else the refusal code it gave or why it did not run: no row is substituted */
    char    bie_supplied_source[160];     /* what the caller's canonical rows are, when it gave them */
    aim_legacy_mc_iqa_component components[AIM_LEGACY_MC_IQA_MAX_COMPONENTS];
    aim_legacy_mc_iqa_sector    sectors[AIM_LEGACY_MC_IQA_MAX_SECTORS];
    aim_legacy_mc_iqa_basin    *basins;   /* [n_basins] */
    aim_legacy_mc_iqa_pair     *pairs;    /* [n_basins * n_basins], row p, column q */
    double *sector_V_cl_ha;               /* [n_sectors * n_basins * n_basins] directed, per sector */
    double *sector_V_xc_ha;
    /* closure: raw sums, never rescaled */
    double  E_total_ha;                   /* sum_p E_intra + sum_{p != q} E_inter */
    double  E_total_effective_ha;         /* sum_p E_effective, the same number by construction */
    double  E_reference_ha;               /* the independent total energy: the caller's, else the analytic molecular sum; NaN when neither */
    double  E_reference_analytic_ha;      /* the analytic molecular sum of the one-body and pair integrals of the state; NaN when not evaluated */
    char    reference_source[96];
    double  closure_residual_ha;          /* E_total - E_reference */
    double  E_bie_total_ha;               /* sum_p E_bie: the canonical partition's own total */
    double  bie_reference_ha;             /* the analytic energy of the state in the canonical route's references (independent of this comparator's) */
    double  bie_closure_residual_ha;      /* E_bie_total - bie_reference, raw */
    double  bie_estimate_ha;              /* the cubature estimate of the canonical route */
    int32_t bie_n_unconverged;
    double  bie_sum_difference_ha;        /* sum_p (E_effective - E_bie): zero when the two partitions close to the same energy, to the sum of their two residuals */
    double  T_sum_rule_max_abs_residual_ha;
    double  population_residual[AIM_LEGACY_MC_IQA_MAX_COMPONENTS]; /* sum over the basins of N_k minus the particle count */
    double  pair_cloud_population_residual[AIM_LEGACY_MC_IQA_MAX_COMPONENTS]; /* the pair cloud's own integral of each density minus the particle count */
    double  one_body_closure_residual_ha; /* kinetic and external terms: the cloud sum against the analytic molecular value */
    double  pair_closure_residual_ha;     /* the six-dimensional sums against the analytic molecular pair energies */
    /* the cloud of the six-dimensional sums */
    int64_t pair_cloud_points;
    int32_t pair_multipole_order;
    double  pair_opening_angle;
    double  pair_flow_population_tolerance;
    char    same_basins_check[96];        /* how the basins of the pair cloud were matched to those of the one-body pass */
    char    provenance_program[96], provenance_method[96], provenance_file[512], provenance_sha256[72];
} aim_legacy_mc_iqa_result;

AIM_API void aim_legacy_mc_iqa_result_free(aim_legacy_mc_iqa_result *result);

/* Run the comparator on a nonrelativistic multicomponent state. Returns AIM_ERR_LEGACY_WALLED without the opt-in, AIM_OK when it
 * ran (the closure residuals are reported, not enforced), and otherwise a refusal: AIM_ERR_UNSUPPORTED with result->refusal_code
 * naming why ("mc_iqa_refused_relativistic_j0", "mc_iqa_refused_relativistic_gamma_mc_rel", "mc_iqa_refused_relativistic_state",
 * "mc_iqa_pair_sector_absent" (the reason names the pair), ...). The result is filled whether or not the comparator ran and must be released with
 * aim_legacy_mc_iqa_result_free. */
AIM_API int32_t aim_legacy_reconcile_mc_iqa(
    int32_t legacy_opt_in,
    aim_ctx *ctx,
    const aim_mc_state *mc,
    const aim_legacy_mc_iqa_options *options,
    aim_legacy_mc_iqa_result *result);

/* The tables of a result as JSON (every field named as in the structs above) and in the legacy group of an AIM-H5 file, under
 * /aim/legacy_literature/shahbazian_mc_iqa. */
AIM_API int32_t aim_legacy_mc_iqa_write_json(int32_t legacy_opt_in, const char *json_path, const aim_legacy_mc_iqa_result *result);
AIM_API int32_t aim_legacy_write_mc_iqa_h5(int32_t legacy_opt_in, const char *h5_path, const aim_legacy_mc_iqa_result *result);

/* Reconciliation with Bader (1990) equilibrium regional-virial definition (-G vs G + V_BIE). */
typedef struct aim_legacy_bader_reconcile {
    int32_t atom_index;
    double  E_virial_assumed;           /* -G(Omega_A): exact only at stationary equilibrium with L=0 */
    double  E_bie_canonical;            /* G(Omega_A) + V_BIE(Omega_A): exact at all geometries */
    double  virial_defect;              /* 2*G(Omega_A) + V_BIE(Omega_A) */
    double  boundary_lagrangian_defect; /* raw K(Omega_A) - G(Omega_A) */
    double  reconciliation_residual;    /* |(E_bie - E_virial_assumed) - virial_defect| */
} aim_legacy_bader_reconcile;

/* Reconciliation with Oviedo Group (Blanco, Martin Pendas, Francisco 2005) pairwise IQA partition. */
typedef struct aim_legacy_oviedo_reconcile {
    int32_t atom_index;
    double  E_self_oviedo;              /* G(A) + V_ne_AA + V_ee_AA */
    double  V_inter_oviedo_halfsum;     /* 0.5 * sum_{B != A} V_inter(A, B) */
    double  E_eff_oviedo;               /* E_self_oviedo + V_inter_oviedo_halfsum */
    double  E_bie_canonical;            /* canonical local punctured-Maxwell E_BIE(Omega_A) */
    double  dV_maxwell_surface;         /* local difference E_eff_oviedo - E_bie_canonical = dV_surf */
} aim_legacy_oviedo_reconcile;

/* Reconciliation with Keith-Bader (IGAIM / CSGT / AIMPAC) CT + polarization dipole partition. */
typedef struct aim_legacy_keith_reconcile {
    int32_t atom_index;
    double  nuclear_charge;
    double  N;
    double  q;
    double  mu_pol_aim[3];              /* canonical atomic polarization moment */
    double  mu_ct_legacy[3];            /* q_A * (R_A - R_origin): origin-dependent when Q_tot != 0 */
    double  mu_bond_flux_aim[3];        /* origin-invariant Kirchhoff bond-charge flux contribution */
} aim_legacy_keith_reconcile;

AIM_API int32_t aim_legacy_reconcile_bader(
    int32_t legacy_opt_in,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    aim_legacy_bader_reconcile *out);

AIM_API int32_t aim_legacy_reconcile_oviedo(
    int32_t legacy_opt_in,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    const double *e_intra,              /* [n_atoms] */
    const double *e_inter_matrix,       /* [n_atoms * n_atoms] */
    aim_legacy_oviedo_reconcile *out);

AIM_API int32_t aim_legacy_reconcile_keith(
    int32_t legacy_opt_in,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    const double *origin_xyz3,          /* nullable; defaults to {0, 0, 0} */
    int32_t n_bonds,                    /* 0 falls back to nearest-neighbor chain/complete graph */
    const int32_t *bond_pairs2,         /* nullable [2 * n_bonds] */
    aim_legacy_keith_reconcile *out);

typedef struct aim_legacy_keith_bader_mc_reconcile {
    int32_t rung_id;
    double  E0_ha;
    double  c2_par_bader_negT;          /* coefficient of F^2 in the clamped -T expectation */
    double  c2_par_lchem_exact;         /* coefficient of F^2 in the same clamped NR total energy */
    double  virial_stark_defect;        /* c2_par_bader_negT - c2_par_lchem_exact */
    double  raw_cation_shift_10bohr;    /* absolute change in raw ionic dipole (e bohr), |10 sum q| */
    double  joint_N_A;                  /* joint-manifold regional expectation */
    double  comp_line_N_A;              /* conditional electron population on classical comparator line */
} aim_legacy_keith_bader_mc_reconcile;

AIM_API int32_t aim_legacy_reconcile_keith_bader_mc(
    int32_t legacy_opt_in,
    const aim_h2p_series_report *series,
    aim_legacy_keith_bader_mc_reconcile *out);

typedef struct aim_legacy_keith_polarizability_reconcile {
    int32_t basin_index;
    int32_t atom_index;
    double  dq_dE[3];
    double  alpha_pol_aim[9];
    double  alpha_ct_legacy[9];      /* (R_A - R_origin) * dq_dE^T: origin-dependent when Q_tot != 0 or dq_dE != 0 */
    double  alpha_total_legacy[9];   /* alpha_pol_aim + alpha_ct_legacy */
    double  alpha_ct_flux_aim[9];    /* canonical origin-invariant 2D IAS conductance charge-flux term */
    double  alpha_total_aim[9];      /* alpha_pol_aim + alpha_ct_flux_aim */
} aim_legacy_keith_polarizability_reconcile;

AIM_API int32_t aim_legacy_reconcile_keith_polarizability(
    int32_t legacy_opt_in,
    int32_t n_basins,
    const aim_electric_basin_result *basins,
    const double *origin_xyz3,       /* nullable; defaults to {0, 0, 0} */
    aim_legacy_keith_polarizability_reconcile *out);

/* Persist quarantined legacy comparison strictly under /aim/legacy_literature/... */
AIM_API int32_t aim_legacy_write_h5(
    int32_t legacy_opt_in,
    const char *h5_path,
    int32_t n_atoms,
    const aim_legacy_bader_reconcile *bader_opt,
    const aim_legacy_oviedo_reconcile *oviedo_opt,
    const aim_legacy_keith_reconcile *keith_opt);

#ifdef __cplusplus
}
#endif

#endif /* AIM_ENABLE_LEGACY_LITERATURE */

#endif /* AIM_LEGACY_H */

#endif

#endif /* AIM_H */
