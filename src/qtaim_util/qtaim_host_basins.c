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
 * qtaim_host_basins.c -- host adapter over the public libqtaim 1.7.0 API.
 *
 * Integrates every atom by itself with qtaim_integrate_atom_adaptive_flat and returns each atom's report.
 *
 * No symmetry reuse. The library's symmetric call (qtaim_integrate_basins_sym, and qtaim_integrate_basins through it)
 * accepts a symmetry operation when the nuclear frame and the density at two points near the centroid are invariant,
 * and then copies atoms. A symmetric frame with an asymmetric density (an electron localised on one of two distant
 * protons, a core hole, a broken-symmetry or charge-localised state, a field) passes that test and gets copied atoms
 * with QTAIM_OK. sym_mode is accepted for the callers' sake and ignored: this is always the C1 integration.
 *
 * NOT FIXED HERE, exposed until libqtaim 1.7.1: the same two-point test sets mirror planes in every wavefunction
 * handle when it is built or loaded. The planes average partner attractors and stop ascent paths from crossing them,
 * also in the per-atom calls used below, and the public interface cannot switch them off. A symmetric nuclear frame
 * whose density differs across a plane away from the centroid gets basins cut along that plane: wrong populations,
 * with converged = 1 and a correct sum. Seen on two H2 molecules 30 bohr apart with unequal bases left and right:
 * about 0.01 electron per atom, |L| about 1e-3 instead of 1e-7. A |L(atom)| far above the other estimates on a
 * symmetric frame is the visible sign.
 *
 * Tighter energies: tol_E = 3e-4 hartree per atom, against 3e-3 in qtaim_integrate_basins*.
 *
 * Returns QTAIM_OK with every output written, also when basins are not converged (*n_unconverged_atoms_out counts
 * them). When compute_iqa is asked of a wavefunction whose data do not determine the pair density
 * (QTAIM_XC_UNAVAILABLE), the basins are integrated without IQA, V_IQA, E_IQA, their sum and their error estimates
 * are NaN, and QTAIM_ERR_UNSUPPORTED is returned with every output written. On any other non-zero status the outputs
 * are not results.
 *
 * SPDX-License-Identifier: MIT
 */
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "QTAIM.h"

#define HOST_TOL_N    5e-5 /* electrons per atom, as qtaim_integrate_basins* */
#define HOST_TOL_E    3e-4 /* hartree per atom */
#define HOST_MAX_RAYS 400000

QTAIM_API int32_t qtaim_host_integrate_basins(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const double *atomic_Z,         /* [natom], or NULL: nuclear_charge is N + q */
    const double *atom_xyz,         /* [3 * natom], or NULL: center is left zero */
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    int32_t sym_mode,               /* ignored */
    int32_t unfold_full_orbit,      /* ignored: every atom is integrated */
    qtaim_atom_result *atoms_out,
    int32_t *n_unique_computed_out, /* may be NULL; the number of atoms */
    double *delta_pair_out,         /* may be NULL */
    double *summary_out4,           /* may be NULL */
    double *report_out9,            /* [9 * natom], rows as qtaim_integrate_atom_adaptive_flat */
    int32_t *n_unconverged_atoms_out);

int32_t qtaim_host_integrate_basins(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    int32_t sym_mode,
    int32_t unfold_full_orbit,
    qtaim_atom_result *atoms_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out4,
    double *report_out9,
    int32_t *n_unconverged_atoms_out)
{
    (void)sym_mode;
    (void)unfold_full_orbit;
    if (!wfn || !atoms_out || !report_out9 || !n_unconverged_atoms_out || n_theta < 2 || n_phi < 4 || n_rad < 4) {
        return QTAIM_ERR_ARG;
    }
    *n_unconverged_atoms_out = 0;
    int32_t no_pair_density = 0;
    if (compute_iqa) {
        int32_t tier = 0;
        int32_t rc_xc = qtaim_wfn_xc_info(wfn, &tier, NULL, NULL);
        if (rc_xc != QTAIM_OK) return rc_xc;
        if (tier == QTAIM_XC_UNAVAILABLE) {
            no_pair_density = 1;
            compute_iqa = 0;
        }
    }
    int32_t nat = qtaim_wfn_natoms(wfn);
    if (nat <= 0) return QTAIM_ERR_ARG;
    memset(atoms_out, 0, (size_t)nat * sizeof(qtaim_atom_result));
    memset(report_out9, 0, 9u * (size_t)nat * sizeof(double));

    double sum_N = 0.0, sum_L = 0.0, sum_E = 0.0, max_L = 0.0;
    for (int32_t a = 0; a < nat; ++a) {
        double row[14];
        int32_t rc = qtaim_integrate_atom_adaptive_flat(ctx, wfn, a, n_theta, n_phi, HOST_TOL_N, HOST_TOL_E,
                                                        HOST_MAX_RAYS, compute_iqa, row, &report_out9[9 * a]);
        if (rc != QTAIM_OK) return rc;
        qtaim_atom_result *r = &atoms_out[a];
        r->atom_index = a;
        r->N = row[0]; r->q = row[1];
        r->dipole[0] = row[2]; r->dipole[1] = row[3]; r->dipole[2] = row[4];
        r->volume = row[5]; r->G = row[6]; r->K = row[7]; r->L = row[8];
        r->E_virial = row[9]; r->V_IQA = row[10]; r->E_IQA = row[11];
        r->dV_surf = row[12]; r->lambda_loc = row[13];
        r->nuclear_charge = atomic_Z ? atomic_Z[a] : row[0] + row[1];
        if (atom_xyz) memcpy(r->center, &atom_xyz[3 * a], 3u * sizeof(double));
        if (no_pair_density) { /* not computed: never E_IQA = G */
            r->V_IQA = r->E_IQA = NAN;
            report_out9[9 * a + 2] = report_out9[9 * a + 4] = NAN;
        }
        sum_N += r->N;
        sum_L += r->L;
        sum_E += r->E_IQA;
        if (fabs(r->L) > max_L) max_L = fabs(r->L);
        if (report_out9[9 * a + 8] == 0.0) ++*n_unconverged_atoms_out;
    }
    if (n_unique_computed_out) *n_unique_computed_out = nat;
    if (delta_pair_out) memset(delta_pair_out, 0, (size_t)nat * (size_t)nat * sizeof(double));
    if (summary_out4) {
        summary_out4[0] = sum_N - qtaim_wfn_nelec(wfn);
        summary_out4[1] = sum_L;
        summary_out4[2] = no_pair_density ? NAN : sum_E;
        summary_out4[3] = max_L;
    }
    return no_pair_density ? QTAIM_ERR_UNSUPPORTED : QTAIM_OK;
}
