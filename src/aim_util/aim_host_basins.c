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
 * aim_host_basins.c -- host adapter over the public libaim 1.2.0 API (hosted bundle of release v1.2.0).
 *
 * Integrates every atom individually with aim_integrate_atom_adaptive_flat and returns each atom's
 * report. Converges atomic energies to tol_E = 3e-4 hartree per atom, returns each basin's achieved
 * error estimates and converged flag, and integrates a wavefunction whose data do not determine
 * the pair density without basin interaction energies (BIE).
 *
 * Quadrature: libaim chooses the angular and radial rules adaptively from tol_N and tol_E, so
 * n_theta, n_phi and n_rad are accepted for caller compatibility and are not used (and so is the
 * environment variable MOLCAS_AIM_GRID).
 *
 * Symmetry: libaim evaluates molecular basins without assuming nuclear-frame symmetry, so
 * sym_mode and unfold_full_orbit are accepted for caller compatibility and every atom is
 * integrated explicitly.
 *
 * Every row is the basin of its own nucleus, and every all-electron nucleus needs a density maximum of its own
 * within 0.3 bohr (CONVENTIONS.md, K3). A nucleus is a centre with atomic_number > 0 and a positive charge;
 * ghost and point-charge centres are none. The maxima are the (3,-3) points of the caller's critical-point
 * search, and all-electron nuclei and maxima are matched one to one, nearest pair first. A nucleus left without
 * one would get an empty basin of charge +Z, and the basin that holds it would lack that charge, so the call
 * returns AIM_HOST_REFUSED before any integration.
 *
 * core_replaced[a] is 0 for an all-electron centre and nonzero where a pseudopotential or ECP replaces at least one
 * core electron of centre a: 1 when the program puts them back as a core density, 2 when it does not (a potential
 * that removes none, GTH on H or He, counts as all-electron). Such a centre needs no density maximum of its own: the
 * full density has one at such a nucleus, the density handed to AIM need not. Maxima within min(2.2, 0.48 d) bohr of
 * it, d the distance to the nearest other nucleus, are its own shell. All-electron nuclei keep their rules and are
 * matched first.
 *
 * A replaced core has further rules. Before any integration it needs a shell of the valence density toward every
 * other nucleus: on the line to it a maximum of the density without the core densities that are put back (the EDF
 * primitives edf_*) at -0.01 <= s <= min(2.2, 0.48 d) bohr from the core (a maximum at the nucleus counts), d the
 * distance to that nucleus, sampled at s = 0.002 k from k = -6. Without one the density does not have the molecule's
 * basins there: the call returns AIM_HOST_NO_SHELL, with shell_toward_out[a] the first such other nucleus and
 * shell_depth_out[a] = -1. (With the core density left in, its own maximum at the nucleus would pass the test.) A
 * core that is put back must also have no second maximum of the density that is integrated in its reach (in the list,
 * besides the one within 0.3 bohr of the nucleus, or on a line at s > 0.01): the library knows one maximum per
 * nucleus and its hollow-core treatment is off with a core density, so that shell has no owner and no table can be
 * right. The call returns AIM_HOST_SEPARATE_SHELL with shell_apart_out[a] = 1. Where every shell
 * is there, shell_toward_out[a] of a core not put back is the nucleus toward which its shell is shallowest and
 * shell_depth_out[a] that depth: the density at the outermost maximum within reach over the density at the first
 * minimum behind it toward that nucleus (at the nucleus itself when there is none). Otherwise both are -1. Only the
 * lines are searched: a shell can be open beside them (the valence shell of iodine in HI is open out to 40 degrees
 * from the bond), which the next rule and the flag of the library remain for. After the integration every basin of a
 * molecule with a replaced core needs |L(Omega)| <= 1e-4 hartree, or its surfaces are not zero-flux surfaces of the
 * density: the call returns AIM_HOST_NOT_ZERO_FLUX with the outputs written, for the refusal to quote, and they are
 * no atomic table. A basin that passes is still not certified where the library marks it not converged.
 *
 * With checks_only nonzero the call returns after the checks that precede the integration (AIM_OK when they pass), so
 * that the caller can print a line before an integration that can take long.
 *
 * nucleus_gap_out then holds, for each such nucleus, the distance to the nearest listed maximum (-2
 * when none is listed) and that maximum's position; it holds -3 for a nucleus with a replaced core and
 * no maximum within 0.3 bohr, and -1 for every other centre. A density maximum that belongs to no
 * nucleus (Li2 has one) would have its electrons spread over the atoms on no topological ground, so
 * the call returns AIM_HOST_REFUSED for it too: *n_extra_out counts such maxima, and extra_out holds
 * position and density of the first max_extra of them. A failed search (n_cps < 0) is returned as it
 * is.
 *
 * Returns AIM_OK with every output written (also when basins are not converged, counted in
 * *n_unconverged_atoms_out). When compute_bie is requested on a wavefunction without a pair
 * density (AIM_XC_UNAVAILABLE), basins are integrated without BIE, V_BIE/E_BIE and their errors
 * are NaN, and AIM_ERR_UNSUPPORTED is returned with outputs populated.
 *
 * SPDX-License-Identifier: MIT
 */
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "aim.h"

#if !AIM_VERSION_AT_LEAST(1, 2, 0)
#  error "the OpenMolcas AIM bridge needs libaim 1.2.0 or later (aim_atom_result.host_basin)"
#endif

#define HOST_NUCLEUS_RADIUS 0.3   /* bohr */
#define HOST_SHELL_RADIUS   2.2   /* bohr, the largest shell of a nucleus with a replaced core */
#define HOST_SHELL_FRACTION 0.48  /* of the distance to the nearest other nucleus */
#define HOST_LINE_STEP      0.002 /* bohr, the sampling of the core shell test */
#define HOST_FLUX_LIMIT     1e-4  /* hartree, the largest |L(Omega)| of a basin next to a replaced core */
#define AIM_HOST_REFUSED (-101)        /* these four lie outside the library's status codes */
#define AIM_HOST_NO_SHELL (-102)
#define AIM_HOST_NOT_ZERO_FLUX (-103)
#define AIM_HOST_SEPARATE_SHELL (-104)
#define AIM_HOST_CORE_PUT_BACK 1       /* core_replaced: replaced and put back as a core density */

/* The constants that aim_molcas_bridge.F90 repeats. */
#define SAME(name, value) _Static_assert((name) == (value), #name " differs from aim_molcas_bridge.F90")
SAME(AIM_EXEC_SERIAL, 0);
SAME(AIM_EXEC_OPENMP, 1);
SAME(AIM_SYM_C1, 0);
SAME(AIM_SYM_MAXIMAL, 1);
SAME(AIM_OK, 0);
SAME(AIM_ERR_UNSUPPORTED, -8);
SAME(AIM_HOST_REFUSED, -101);
SAME(AIM_HOST_NO_SHELL, -102);
SAME(AIM_HOST_NOT_ZERO_FLUX, -103);
SAME(AIM_HOST_SEPARATE_SHELL, -104);
#undef SAME

/* sizeof(aim_cp) (which = 0) and sizeof(aim_atom_result) (which = 1), which the Fortran BIND(C)
 * mirrors are compared with before libaim writes into one of them; 0 for another value of which. */
AIM_API int64_t aim_host_struct_size(int32_t which);

int64_t aim_host_struct_size(int32_t which)
{
    if (which == 0) return (int64_t)sizeof(aim_cp);
    if (which == 1) return (int64_t)sizeof(aim_atom_result);
    return 0;
}

#define HOST_TOL_N    5e-5 /* electrons per atom */
#define HOST_TOL_E    3e-4 /* hartree per atom */
#define HOST_MAX_RAYS 400000

static double host_distance(const double *a, const double *b)
{
    return sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
}

static int host_is_nucleus(int32_t a, const int32_t *atomic_number, const double *atomic_Z)
{
    return atomic_number[a] > 0 && atomic_Z[a] > 0.0;
}

/* The radius of the shell of a nucleus with a replaced core: min(2.2, 0.48 d) bohr, d the distance to the nearest
 * other nucleus. */
static double host_shell_radius(int32_t a, int32_t nat, const int32_t *atomic_number, const double *atomic_Z,
                                const double *atom_xyz)
{
    double radius = HOST_SHELL_RADIUS;
    for (int32_t b = 0; b < nat; ++b) {
        if (b == a || !host_is_nucleus(b, atomic_number, atomic_Z)) continue;
        double r = HOST_SHELL_FRACTION * host_distance(&atom_xyz[3 * a], &atom_xyz[3 * b]);
        if (r < radius) radius = r;
    }
    return radius;
}

/* 1 when a maximum of the list lies within radius of x. */
static int host_maximum_within(int32_t n_cps, const aim_cp *cps, const double *x, double radius)
{
    for (int32_t i = 0; i < n_cps; ++i) {
        if (cps[i].type == AIM_CP_ATTRACTOR && host_distance(cps[i].xyz, x) <= radius) return 1;
    }
    return 0;
}

/* rho at x = ra + 0.002 k (rb - ra)/d, k = first .. first + n - 1 */
static int32_t host_line_density(aim_ctx *ctx, const aim_wfn *wfn, const double *ra, const double *rb, double d,
                                 int64_t first, int64_t n, double *xyz, double *rho)
{
    for (int64_t i = 0; i < n; ++i) {
        double step = HOST_LINE_STEP * (double)(first + i);
        for (int k = 0; k < 3; ++k) xyz[3 * i + k] = ra[k] + step * (rb[k] - ra[k]) / d;
    }
    return aim_eval_density_batch(ctx, wfn, (aim_int)n, xyz, 0, 0, rho, NULL, NULL, NULL, NULL, NULL);
}

/* The core densities that are put back, as the caller gave them to aim_wfn_set_edf_primitives. */
typedef struct {
    int32_t n;
    const int32_t *atom, *type;
    const double *exponent, *coefficient, *atom_xyz;
} host_core;

/* rho less the core densities at the n points xyz */
static int32_t host_subtract_core(const host_core *core, int64_t n, const double *xyz, double *rho)
{
    for (int32_t k = 0; k < core->n; ++k) {
        int32_t lxyz[3];
        int32_t status = aim_keith_type_to_lxyz(core->type[k], lxyz);
        if (status != AIM_OK) return status;
        const double *centre = &core->atom_xyz[3 * core->atom[k]];
        for (int64_t i = 0; i < n; ++i) {
            double value = core->coefficient[k], r2 = 0.0;
            for (int m = 0; m < 3; ++m) {
                double x = xyz[3 * i + m] - centre[m];
                for (int32_t p = 0; p < lxyz[m]; ++p) value *= x;
                r2 += x * x;
            }
            rho[i] -= value * exp(-core->exponent[k] * r2);
        }
    }
    return AIM_OK;
}

/* The maxima on the line from the replaced core at ra to the nucleus at rb, d the distance, within min(2.2, 0.48 d)
 * bohr of ra. Of the valence density: *top_out is the density of the outermost one (-1 when there is none) and *k_out
 * its sample. Of the density that is integrated: *second_out is 1 when one lies off the nucleus, at s > 0.01. xyz and
 * rho hold n_max points. */
static int32_t host_line_maxima(aim_ctx *ctx, const aim_wfn *wfn, const host_core *core, const double *ra,
                                const double *rb, double d, double *xyz, double *rho, int64_t *k_out,
                                double *top_out, int32_t *second_out)
{
    double reach = HOST_SHELL_FRACTION * d < HOST_SHELL_RADIUS ? HOST_SHELL_FRACTION * d : HOST_SHELL_RADIUS;
    int64_t end = (int64_t)(d / HOST_LINE_STEP); /* the k of the partner */
    int64_t last = (int64_t)(reach / HOST_LINE_STEP) + 2; /* one step beyond reach, for the neighbour */
    if (end < last) last = end;
    *k_out = 0;
    *top_out = -1.0;
    *second_out = 0;
    int32_t status = host_line_density(ctx, wfn, ra, rb, d, -6, last + 7, xyz, rho);
    if (status != AIM_OK) return status;
    for (int64_t i = 1; i < last + 6; ++i) {
        double at = HOST_LINE_STEP * (double)(i - 6);
        if (at > 0.01 && at <= reach && rho[i] > rho[i - 1] && rho[i] >= rho[i + 1]) *second_out = 1;
    }
    status = host_subtract_core(core, last + 7, xyz, rho);
    if (status != AIM_OK) return status;
    for (int64_t i = 1; i < last + 6; ++i) {
        double at = HOST_LINE_STEP * (double)(i - 6);
        if (at >= -0.01 && at <= reach && rho[i] > rho[i - 1] && rho[i] >= rho[i + 1]) {
            *k_out = i - 6;
            *top_out = rho[i];
        }
    }
    return AIM_OK;
}

/* The depth of the shell whose maximum is at sample k_top with density top: top over the valence density at the first
 * minimum behind it toward rb, or at rb when there is none. */
static int32_t host_shell_depth(aim_ctx *ctx, const aim_wfn *wfn, const host_core *core, const double *ra,
                                const double *rb, double d, int64_t k_top, double top, int64_t n_max, double *xyz,
                                double *rho, double *depth_out)
{
    int64_t end = (int64_t)(d / HOST_LINE_STEP);
    for (int64_t first = k_top;; ) { /* walk on in pieces */
        int64_t stop = first + n_max - 1 < end ? first + n_max - 1 : end;
        int64_t n = stop - first + 1;
        if (n < 1) n = 1;
        int32_t status = host_line_density(ctx, wfn, ra, rb, d, first, n, xyz, rho);
        if (status == AIM_OK) status = host_subtract_core(core, n, xyz, rho);
        if (status != AIM_OK) return status;
        for (int64_t i = 1; i < n - 1; ++i) {
            if (rho[i] < rho[i - 1] && rho[i] <= rho[i + 1]) {
                *depth_out = top / rho[i];
                return AIM_OK;
            }
        }
        if (stop >= end) {
            *depth_out = top / rho[n - 1];
            return AIM_OK;
        }
        first = stop - 1;
    }
}

/* The number of nuclei with a replaced core that lack a shell toward another nucleus, or a library status when
 * negative. toward_out, depth_out and apart_out are as described above; apart_out from the lines only. */
static int32_t host_core_shells(aim_ctx *ctx, const aim_wfn *wfn, const host_core *core, int32_t nat,
                                const int32_t *atomic_number, const int32_t *core_replaced, const double *atomic_Z,
                                const double *atom_xyz, int32_t *toward_out, double *depth_out, int32_t *apart_out)
{
    const int64_t n_max = (int64_t)(HOST_SHELL_RADIUS / HOST_LINE_STEP) + 16;
    double *xyz = (double *)malloc(3u * (size_t)n_max * sizeof(*xyz));
    double *rho = (double *)malloc((size_t)n_max * sizeof(*rho));
    if (!xyz || !rho) {
        free(xyz);
        free(rho);
        return AIM_ERR_NOMEM;
    }
    int32_t count = 0, status = AIM_OK;
    for (int32_t a = 0; a < nat && status == AIM_OK; ++a) {
        toward_out[a] = -1;
        depth_out[a] = -1.0;
        apart_out[a] = 0;
        if (!core_replaced[a] || !host_is_nucleus(a, atomic_number, atomic_Z)) continue;
        for (int32_t b = 0; b < nat; ++b) {
            if (b == a || !host_is_nucleus(b, atomic_number, atomic_Z)) continue;
            const double *ra = &atom_xyz[3 * a];
            const double *rb = &atom_xyz[3 * b];
            double d = host_distance(ra, rb), top = -1.0, depth = -1.0;
            int64_t k_top = 0;
            int32_t second = 0;
            status = host_line_maxima(ctx, wfn, core, ra, rb, d, xyz, rho, &k_top, &top, &second);
            if (status != AIM_OK) break;
            if (top < 0.0) { /* no shell toward b */
                toward_out[a] = b;
                depth_out[a] = -1.0;
                ++count;
                break;
            }
            if (core_replaced[a] == AIM_HOST_CORE_PUT_BACK) { /* its depth would be that of the core */
                if (second) apart_out[a] = 1;
                continue;
            }
            status = host_shell_depth(ctx, wfn, core, ra, rb, d, k_top, top, n_max, xyz, rho, &depth);
            if (status != AIM_OK) break;
            if (depth_out[a] < 0.0 || depth < depth_out[a]) {
                toward_out[a] = b;
                depth_out[a] = depth;
            }
        }
    }
    free(xyz);
    free(rho);
    return status == AIM_OK ? count : status;
}

/* apart_out[a] = 1 where a core that is put back has a listed maximum in its reach besides the one at its nucleus. */
static void host_listed_apart(int32_t nat, const int32_t *atomic_number, const int32_t *core_replaced,
                              const double *atomic_Z, const double *atom_xyz, int32_t n_cps, const aim_cp *cps,
                              int32_t *apart_out)
{
    for (int32_t a = 0; a < nat; ++a) {
        if (core_replaced[a] != AIM_HOST_CORE_PUT_BACK || !host_is_nucleus(a, atomic_number, atomic_Z)) continue;
        double radius = host_shell_radius(a, nat, atomic_number, atomic_Z, atom_xyz);
        double best = HOST_NUCLEUS_RADIUS;
        int32_t core = -1;
        for (int32_t i = 0; i < n_cps; ++i) {
            if (cps[i].type != AIM_CP_ATTRACTOR) continue;
            double d = host_distance(cps[i].xyz, &atom_xyz[3 * a]);
            if (d <= best) { best = d; core = i; }
        }
        for (int32_t i = 0; i < n_cps; ++i) {
            if (i == core || cps[i].type != AIM_CP_ATTRACTOR) continue;
            if (host_distance(cps[i].xyz, &atom_xyz[3 * a]) <= radius) apart_out[a] = 1;
        }
    }
}

/* The number of all-electron nuclei without a maximum of their own, or AIM_ERR_NOMEM. *n_extra_out counts the
 * maxima that no nucleus owns, and extra_out takes the position and the density of the first max_extra of them. */
static int32_t host_nuclei_without_maximum(
    int32_t nat, const int32_t *atomic_number, const int32_t *core_replaced, const double *atomic_Z,
    const double *atom_xyz, int32_t n_cps, const aim_cp *cps, double *gap_out, int32_t max_extra, double *extra_out,
    int32_t *n_extra_out)
{
    int32_t *owns = (int32_t *)calloc((size_t)nat, sizeof(*owns));
    int32_t *taken = (int32_t *)calloc((size_t)n_cps + 1u, sizeof(*taken));
    if (!owns || !taken) {
        free(owns);
        free(taken);
        return AIM_ERR_NOMEM;
    }
    for (;;) {
        double best = HOST_NUCLEUS_RADIUS;
        int32_t best_a = -1, best_i = -1;
        for (int32_t a = 0; a < nat; ++a) {
            if (owns[a] || core_replaced[a] || !host_is_nucleus(a, atomic_number, atomic_Z)) continue;
            for (int32_t i = 0; i < n_cps; ++i) {
                if (taken[i] || cps[i].type != AIM_CP_ATTRACTOR) continue;
                double d = host_distance(cps[i].xyz, &atom_xyz[3 * a]);
                if (d <= best) { best = d; best_a = a; best_i = i; }
            }
        }
        if (best_a < 0) break;
        owns[best_a] = 1;
        taken[best_i] = 1;
    }
    for (int32_t a = 0; a < nat; ++a) { /* the shells of the nuclei with replaced cores */
        if (!core_replaced[a] || !host_is_nucleus(a, atomic_number, atomic_Z)) continue;
        double radius = host_shell_radius(a, nat, atomic_number, atomic_Z, atom_xyz);
        for (int32_t i = 0; i < n_cps; ++i) {
            if (cps[i].type != AIM_CP_ATTRACTOR) continue;
            if (host_distance(cps[i].xyz, &atom_xyz[3 * a]) <= radius) taken[i] = 1;
        }
    }
    int32_t missing = 0;
    for (int32_t a = 0; a < nat; ++a) {
        double *gap = &gap_out[4 * a];
        gap[0] = -1.0;
        gap[1] = gap[2] = gap[3] = 0.0;
        if (core_replaced[a] && host_is_nucleus(a, atomic_number, atomic_Z)) {
            if (!host_maximum_within(n_cps, cps, &atom_xyz[3 * a], HOST_NUCLEUS_RADIUS)) gap[0] = -3.0;
            continue;
        }
        if (owns[a] || !host_is_nucleus(a, atomic_number, atomic_Z)) continue;
        ++missing;
        gap[0] = -2.0;
        for (int32_t i = 0; i < n_cps; ++i) {
            if (cps[i].type != AIM_CP_ATTRACTOR) continue;
            double d = host_distance(cps[i].xyz, &atom_xyz[3 * a]);
            if (gap[0] < 0.0 || d < gap[0]) {
                gap[0] = d;
                memcpy(&gap[1], cps[i].xyz, 3u * sizeof(double));
            }
        }
    }
    for (int32_t i = 0; i < n_cps; ++i) {
        if (taken[i] || cps[i].type != AIM_CP_ATTRACTOR) continue;
        if (*n_extra_out < max_extra) {
            memcpy(&extra_out[4 * *n_extra_out], cps[i].xyz, 3u * sizeof(double));
            extra_out[4 * *n_extra_out + 3] = cps[i].rho;
        }
        ++*n_extra_out;
    }
    free(owns);
    free(taken);
    return missing;
}

AIM_API int32_t aim_host_integrate_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const double *atomic_Z,         /* [natom] */
    const double *atom_xyz,         /* [3 * natom] */
    int32_t n_theta,                /* ignored: libaim adapts the angular rule */
    int32_t n_phi,                  /* ignored */
    int32_t n_rad,                  /* ignored: libaim adapts the radial rule */
    int32_t compute_bie,
    int32_t sym_mode,               /* ignored */
    int32_t unfold_full_orbit,      /* ignored: every atom is integrated */
    aim_atom_result *atoms_out,
    int32_t *n_unique_computed_out, /* may be NULL; the number of atoms */
    double *delta_pair_out,         /* may be NULL */
    double *summary_out4,           /* may be NULL */
    double *report_out9,            /* [9 * natom], rows as aim_integrate_atom_adaptive_flat */
    int32_t *n_unconverged_atoms_out,
    const int32_t *atomic_number,   /* [natom], 0 for a ghost or point-charge centre */
    const int32_t *core_replaced,   /* [natom], nonzero where a pseudopotential replaces core electrons */
    int32_t n_edf,                  /* the core densities put back, as given to aim_wfn_set_edf_primitives */
    const int32_t *edf_atom,        /* [n_edf], 0-based */
    const int32_t *edf_type,        /* [n_edf] */
    const double *edf_exp,          /* [n_edf] */
    const double *edf_coeff,        /* [n_edf] */
    int32_t n_cps,
    const aim_cp *cps,              /* [n_cps] from aim_find_critical_points */
    double *nucleus_gap_out,        /* [4 * natom] */
    int32_t max_extra,
    double *extra_out,              /* [4 * max_extra], maxima at no nucleus: position and density */
    int32_t *n_extra_out,
    int32_t *shell_toward_out,      /* [natom] */
    double *shell_depth_out,        /* [natom] */
    int32_t *shell_apart_out,       /* [natom] */
    int32_t checks_only);

int32_t aim_host_integrate_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_theta,                /* ignored: libaim adapts the angular rule */
    int32_t n_phi,                  /* ignored */
    int32_t n_rad,                  /* ignored: libaim adapts the radial rule */
    int32_t compute_bie,
    int32_t sym_mode,
    int32_t unfold_full_orbit,
    aim_atom_result *atoms_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out4,
    double *report_out9,
    int32_t *n_unconverged_atoms_out,
    const int32_t *atomic_number,
    const int32_t *core_replaced,
    int32_t n_edf,
    const int32_t *edf_atom,
    const int32_t *edf_type,
    const double *edf_exp,
    const double *edf_coeff,
    int32_t n_cps,
    const aim_cp *cps,
    double *nucleus_gap_out,
    int32_t max_extra,
    double *extra_out,
    int32_t *n_extra_out,
    int32_t *shell_toward_out,
    double *shell_depth_out,
    int32_t *shell_apart_out,
    int32_t checks_only)
{
    (void)n_theta;
    (void)n_phi;
    (void)n_rad;
    (void)sym_mode;
    (void)unfold_full_orbit;
    if (!wfn || !atomic_Z || !atom_xyz || !atoms_out || !report_out9 || !n_unconverged_atoms_out || !atomic_number ||
        !core_replaced || !cps || !nucleus_gap_out ||
        max_extra < 0 || (max_extra > 0 && !extra_out) || !n_extra_out || !shell_toward_out ||
        !shell_depth_out || !shell_apart_out || n_edf < 0 ||
        (n_edf > 0 && (!edf_atom || !edf_type || !edf_exp || !edf_coeff))) {
        return AIM_ERR_ARG;
    }
    *n_extra_out = 0;
    *n_unconverged_atoms_out = 0;
    if (n_unique_computed_out) *n_unique_computed_out = 0;
    int32_t no_pair_density = 0;
    if (compute_bie) {
        int32_t tier = 0;
        int32_t rc_xc = aim_wfn_xc_info(wfn, &tier, NULL, NULL);
        if (rc_xc != AIM_OK) return rc_xc;
        if (tier == AIM_XC_UNAVAILABLE) {
            no_pair_density = 1;
            compute_bie = 0;
        }
    }
    int32_t nat = aim_wfn_natoms(wfn);
    if (nat <= 0) return AIM_ERR_ARG;
    memset(atoms_out, 0, (size_t)nat * sizeof(aim_atom_result));
    memset(report_out9, 0, 9u * (size_t)nat * sizeof(double));
    for (int32_t k = 0; k < n_edf; ++k) {
        if (edf_atom[k] < 0 || edf_atom[k] >= nat) return AIM_ERR_ARG;
    }
    const host_core core = {n_edf, edf_atom, edf_type, edf_exp, edf_coeff, atom_xyz};
    int32_t bare = host_core_shells(ctx, wfn, &core, nat, atomic_number, core_replaced, atomic_Z, atom_xyz,
                                    shell_toward_out, shell_depth_out, shell_apart_out);
    if (bare < 0) return bare;
    if (bare > 0) return AIM_HOST_NO_SHELL;
    if (n_cps < 0) return n_cps;
    host_listed_apart(nat, atomic_number, core_replaced, atomic_Z, atom_xyz, n_cps, cps, shell_apart_out);
    for (int32_t a = 0; a < nat; ++a) {
        if (shell_apart_out[a]) return AIM_HOST_SEPARATE_SHELL;
    }
    int32_t missing = host_nuclei_without_maximum(nat, atomic_number, core_replaced, atomic_Z, atom_xyz, n_cps, cps,
                                                  nucleus_gap_out, max_extra, extra_out, n_extra_out);
    if (missing < 0) return missing;
    if (missing > 0 || *n_extra_out > 0) return AIM_HOST_REFUSED;
    if (checks_only) return AIM_OK;

    double sum_N = 0.0, sum_L = 0.0, sum_E = 0.0, max_L = 0.0;
    for (int32_t a = 0; a < nat; ++a) {
        double row[14];
        int32_t rc = aim_integrate_atom_adaptive_flat(ctx, wfn, a, HOST_TOL_N, HOST_TOL_E,
                                                      HOST_MAX_RAYS, compute_bie, row, &report_out9[9 * a]);
        if (rc != AIM_OK) return rc;
        aim_atom_result *r = &atoms_out[a];
        r->atom_index = a;
        r->N = row[0]; r->q = row[1];
        r->dipole[0] = row[2]; r->dipole[1] = row[3]; r->dipole[2] = row[4];
        r->volume = row[5]; r->G = row[6]; r->K = row[7]; r->L = row[8];
        r->reserved_energy = row[9]; r->V_BIE = row[10]; r->E_BIE = row[11];
        r->dV_surf = row[12]; r->lambda_loc = row[13];
        r->nuclear_charge = atomic_Z[a];
        memcpy(r->center, &atom_xyz[3 * a], 3u * sizeof(double));
        if (no_pair_density) { /* not computed: never E_BIE = G */
            r->V_BIE = r->E_BIE = NAN;
            report_out9[9 * a + 2] = report_out9[9 * a + 4] = NAN;
        }
        sum_N += r->N;
        sum_L += r->L;
        sum_E += r->E_BIE;
        if (fabs(r->L) > max_L) max_L = fabs(r->L);
        if (report_out9[9 * a + 8] == 0.0) ++*n_unconverged_atoms_out;
    }
    int32_t replaced_core = 0;
    for (int32_t a = 0; a < nat; ++a) {
        if (core_replaced[a] && host_is_nucleus(a, atomic_number, atomic_Z)) replaced_core = 1;
    }
    int32_t not_zero_flux = 0;
    for (int32_t a = 0; a < nat && replaced_core; ++a) {
        if (!(fabs(atoms_out[a].L) <= HOST_FLUX_LIMIT)) not_zero_flux = 1;
    }
    if (n_unique_computed_out) *n_unique_computed_out = nat;
    if (delta_pair_out) memset(delta_pair_out, 0, (size_t)nat * (size_t)nat * sizeof(double));
    if (summary_out4) {
        summary_out4[0] = sum_N - aim_wfn_nelec(wfn);
        summary_out4[1] = sum_L;
        summary_out4[2] = no_pair_density ? NAN : sum_E;
        summary_out4[3] = max_L;
    }
    if (not_zero_flux) return AIM_HOST_NOT_ZERO_FLUX;
    return no_pair_density ? AIM_ERR_UNSUPPORTED : AIM_OK;
}
