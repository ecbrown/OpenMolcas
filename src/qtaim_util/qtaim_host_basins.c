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
 * qtaim_integrate_basins and qtaim_integrate_basins_sym say only by QTAIM_ERR_CONVERGE that some basin is not
 * converged, and drop the report. This entry point gives the same atoms and summary (same tolerances, same symmetry
 * projection) from qtaim_integrate_atom_adaptive_flat, and returns each atom's report so the host can print it.
 * The symmetry test repeats the library's (nuclear framework and density at two probe points about the centroid).
 *
 * Returns QTAIM_OK with every output written, also when basins are not converged (*n_unconverged_atoms_out counts
 * them; the library's symmetric call returns QTAIM_ERR_CONVERGE then). When compute_iqa is asked of a wavefunction
 * whose data do not determine the pair density (QTAIM_XC_UNAVAILABLE), the basins are integrated without IQA,
 * V_IQA, E_IQA, their sum and their error estimates are NaN, and QTAIM_ERR_UNSUPPORTED is returned with every
 * output written. On any other non-zero status the outputs are not results.
 *
 * SPDX-License-Identifier: MIT
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "QTAIM.h"

/* the rule of qtaim_integrate_basins* as stated in QTAIM.h */
#define HOST_TOL_N    5e-5
#define HOST_TOL_E    3e-3
#define HOST_MAX_RAYS 400000

QTAIM_API int32_t qtaim_host_integrate_basins(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const double *atomic_Z,     /* [natom], or NULL: no symmetry projection */
    const double *atom_xyz,     /* [3 * natom], or NULL: no symmetry projection */
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    int32_t sym_mode,
    int32_t unfold_full_orbit,
    qtaim_atom_result *atoms_out,
    int32_t *n_unique_computed_out, /* may be NULL */
    double *delta_pair_out,         /* may be NULL */
    double *summary_out4,           /* may be NULL */
    double *report_out9,            /* [9 * natom], rows as qtaim_integrate_atom_adaptive_flat */
    int32_t *n_unconverged_atoms_out);

static int host_check_op(qtaim_ctx *ctx, const qtaim_wfn *wfn, int32_t nat, const double *Z, const double *xyz,
                         const double cbar[3], const double R[9], int32_t *perm)
{
    for (int32_t a = 0; a < nat; ++a) {
        double d[3], t[3];
        for (int i = 0; i < 3; ++i) d[i] = xyz[3 * a + i] - cbar[i];
        for (int i = 0; i < 3; ++i) t[i] = cbar[i] + R[3 * i] * d[0] + R[3 * i + 1] * d[1] + R[3 * i + 2] * d[2];
        int32_t match = -1;
        for (int32_t b = 0; b < nat; ++b) {
            if (fabs(Z[a] - Z[b]) > 1e-8) continue;
            double e0 = t[0] - xyz[3 * b], e1 = t[1] - xyz[3 * b + 1], e2 = t[2] - xyz[3 * b + 2];
            if (e0 * e0 + e1 * e1 + e2 * e2 < 1e-14) { match = b; break; }
        }
        if (match < 0) return 0;
        perm[a] = match;
    }
    static const double probes[2][3] = {{0.31, -0.47, 0.63}, {-0.59, 0.23, -0.41}};
    for (int p = 0; p < 2; ++p) {
        double x[6], rho[2] = {0.0, 0.0};
        for (int i = 0; i < 3; ++i) {
            x[i] = cbar[i] + probes[p][i];
            x[3 + i] = cbar[i] + R[3 * i] * probes[p][0] + R[3 * i + 1] * probes[p][1] + R[3 * i + 2] * probes[p][2];
        }
        if (qtaim_eval_density_batch(ctx, wfn, 2, x, 0, 0, rho, NULL, NULL, NULL, NULL, NULL) != QTAIM_OK) return 0;
        if (fabs(rho[0] - rho[1]) > 1e-10 * (1.0 + fabs(rho[0]))) return 0;
    }
    return 1;
}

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
    int32_t *rep_of = (int32_t *)malloc((size_t)nat * sizeof(int32_t));
    int32_t *perm = (int32_t *)malloc((size_t)nat * sizeof(int32_t));
    int32_t *op_of = (int32_t *)malloc((size_t)nat * sizeof(int32_t));
    if (!rep_of || !perm || !op_of) {
        free(rep_of); free(perm); free(op_of);
        return QTAIM_ERR_NOMEM;
    }
    static const double ops[9][9] = {
        {-1,0,0,  0,-1,0,  0,0,-1}, {-1,0,0,  0, 1,0,  0,0, 1}, { 1,0,0,  0,-1,0,  0,0, 1},
        { 1,0,0,  0, 1,0,  0,0,-1}, {-1,0,0,  0,-1,0,  0,0, 1}, {-1,0,0,  0, 1,0,  0,0,-1},
        { 1,0,0,  0,-1,0,  0,0,-1}, { 0,1,0,  0, 0,1,  1,0, 0}, { 0,0,1,  1, 0,0,  0,1, 0}
    };
    for (int32_t a = 0; a < nat; ++a) { rep_of[a] = a; op_of[a] = -1; }
    if (sym_mode == QTAIM_SYM_MAXIMAL && nat > 1 && atomic_Z && atom_xyz) {
        double cbar[3] = {0.0, 0.0, 0.0};
        for (int32_t a = 0; a < nat; ++a) {
            for (int i = 0; i < 3; ++i) cbar[i] += atom_xyz[3 * a + i] / (double)nat;
        }
        for (int ic = 0; ic < 9; ++ic) {
            if (!host_check_op(ctx, wfn, nat, atomic_Z, atom_xyz, cbar, ops[ic], perm)) continue;
            for (int32_t src = 0; src < nat; ++src) {
                int32_t dst = perm[src];
                if (rep_of[src] == src && dst > src && rep_of[dst] == dst) {
                    rep_of[dst] = src;
                    op_of[dst] = ic;
                }
            }
        }
    }

    int32_t rc = QTAIM_OK, n_computed = 0;
    memset(atoms_out, 0, (size_t)nat * sizeof(qtaim_atom_result));
    memset(report_out9, 0, 9u * (size_t)nat * sizeof(double));
    for (int32_t a = 0; a < nat && rc == QTAIM_OK; ++a) {
        if (rep_of[a] != a) continue;
        double row[14];
        rc = qtaim_integrate_atom_adaptive_flat(ctx, wfn, a, n_theta, n_phi, HOST_TOL_N, HOST_TOL_E, HOST_MAX_RAYS,
                                                compute_iqa, row, &report_out9[9 * a]);
        if (rc != QTAIM_OK) break;
        qtaim_atom_result *r = &atoms_out[a];
        r->atom_index = a;
        r->N = row[0]; r->q = row[1];
        r->dipole[0] = row[2]; r->dipole[1] = row[3]; r->dipole[2] = row[4];
        r->volume = row[5]; r->G = row[6]; r->K = row[7]; r->L = row[8];
        r->E_virial = row[9]; r->V_IQA = row[10]; r->E_IQA = row[11];
        r->dV_surf = row[12]; r->lambda_loc = row[13];
        r->nuclear_charge = row[0] + row[1];
        if (atomic_Z) r->nuclear_charge = atomic_Z[a];
        if (atom_xyz) memcpy(r->center, &atom_xyz[3 * a], 3u * sizeof(double));
        if (no_pair_density) { /* not computed: never E_IQA = G */
            r->V_IQA = r->E_IQA = NAN;
            report_out9[9 * a + 2] = report_out9[9 * a + 4] = NAN;
        }
        ++n_computed;
    }

    if (rc == QTAIM_OK && unfold_full_orbit) {
        for (int32_t a = 0; a < nat; ++a) {
            int32_t s = rep_of[a];
            if (s == a) continue;
            const qtaim_atom_result *src = &atoms_out[s];
            qtaim_atom_result *dst = &atoms_out[a];
            const double *R = ops[op_of[a]];
            *dst = *src;
            dst->atom_index = a;
            memcpy(dst->center, &atom_xyz[3 * a], 3u * sizeof(double));
            for (int i = 0; i < 3; ++i) {
                dst->dipole[i] = R[3 * i] * src->dipole[0] + R[3 * i + 1] * src->dipole[1]
                               + R[3 * i + 2] * src->dipole[2];
            }
            memcpy(&report_out9[9 * a], &report_out9[9 * s], 9u * sizeof(double));
        }
    }

    if (rc == QTAIM_OK) {
        double sum_N = 0.0, sum_L = 0.0, sum_E = 0.0, max_L = 0.0;
        for (int32_t a = 0; a < nat; ++a) {
            int32_t i = unfold_full_orbit ? a : rep_of[a];
            sum_N += atoms_out[i].N;
            sum_L += atoms_out[i].L;
            sum_E += atoms_out[i].E_IQA;
            if (fabs(atoms_out[i].L) > max_L) max_L = fabs(atoms_out[i].L);
            if (report_out9[9 * i + 8] == 0.0) ++*n_unconverged_atoms_out;
        }
        if (n_unique_computed_out) *n_unique_computed_out = n_computed;
        if (delta_pair_out) memset(delta_pair_out, 0, (size_t)nat * (size_t)nat * sizeof(double));
        if (summary_out4) {
            summary_out4[0] = sum_N - qtaim_wfn_nelec(wfn);
            summary_out4[1] = sum_L;
            summary_out4[2] = no_pair_density ? NAN : sum_E;
            summary_out4[3] = max_L;
        }
    }
    free(rep_of); free(perm); free(op_of);
    if (rc == QTAIM_OK && no_pair_density) rc = QTAIM_ERR_UNSUPPORTED;
    return rc;
}
