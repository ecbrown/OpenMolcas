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
 * Every row is the basin of its own nucleus. The rule of CONVENTIONS.md K3 for a nucleus without a
 * density maximum of its own, which `aim run` applies, is not applied here: no host is assigned
 * (host_basin is 0 in every row), and the capture ball of such a nucleus fails its check, so the basins
 * are reported as not converged. A density maximum that belongs to no nucleus gets no row: its
 * electrons are shared among the atoms and the basins are reported as not converged.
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
#include <string.h>

#include "aim.h"

#if !AIM_VERSION_AT_LEAST(1, 2, 0)
#  error "the OpenMolcas AIM bridge needs libaim 1.2.0 or later (aim_atom_result.host_basin)"
#endif

/* The constants that aim_molcas_bridge.F90 repeats. */
#define SAME(name, value) _Static_assert((name) == (value), #name " differs from aim_molcas_bridge.F90")
SAME(AIM_EXEC_SERIAL, 0);
SAME(AIM_EXEC_OPENMP, 1);
SAME(AIM_SYM_C1, 0);
SAME(AIM_SYM_MAXIMAL, 1);
SAME(AIM_OK, 0);
SAME(AIM_ERR_UNSUPPORTED, -8);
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

AIM_API int32_t aim_host_integrate_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const double *atomic_Z,         /* [natom], or NULL: nuclear_charge is N + q */
    const double *atom_xyz,         /* [3 * natom], or NULL: center is left zero */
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
    int32_t *n_unconverged_atoms_out);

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
    int32_t *n_unconverged_atoms_out)
{
    (void)n_theta;
    (void)n_phi;
    (void)n_rad;
    (void)sym_mode;
    (void)unfold_full_orbit;
    if (!wfn || !atoms_out || !report_out9 || !n_unconverged_atoms_out) {
        return AIM_ERR_ARG;
    }
    *n_unconverged_atoms_out = 0;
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
        r->nuclear_charge = atomic_Z ? atomic_Z[a] : row[0] + row[1];
        if (atom_xyz) memcpy(r->center, &atom_xyz[3 * a], 3u * sizeof(double));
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
    if (n_unique_computed_out) *n_unique_computed_out = nat;
    if (delta_pair_out) memset(delta_pair_out, 0, (size_t)nat * (size_t)nat * sizeof(double));
    if (summary_out4) {
        summary_out4[0] = sum_N - aim_wfn_nelec(wfn);
        summary_out4[1] = sum_L;
        summary_out4[2] = no_pair_density ? NAN : sum_E;
        summary_out4[3] = max_L;
    }
    return no_pair_density ? AIM_ERR_UNSUPPORTED : AIM_OK;
}
