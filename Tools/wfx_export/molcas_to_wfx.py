#!/usr/bin/env python3
"""
molcas_to_wfx.py — OpenMolcas HDF5 (.rassi.h5 / .rasscf.h5 / .mclr.h5 / .scf.h5 / .krgas.h5)
to AIM-WFX-3.0 / PGA-WFX-2.0 Exporter & Verifier

Converts OpenMolcas multi-spin RASSCF + RASSI + MCLR, SCF, and KR-SA-GASSCF HDF5
wavefunctions into compliant AIM-WFX-3.0 / PGA-WFX-2.0 Expanded .wfx files with exact
primitive Cartesian GTO unfolding (Seward Nrmlz + Real_Spherical solid harmonics +
DESYM_MATRIX symmetry unfolding), Wigner-Eckart spin-changing transition densities,
AMFI spin-orbit couplings, MCLR Z-vector relaxed 1-RDMs, analytical L2 overlap /
trace checks, and <AIM ...> augmented result-block parsing.
"""

import argparse
import json
import math
import os
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

import h5py
import numpy as np

WFX_TYPES: List[Tuple[int, int, int]] = [
    (0, 0, 0),
    (1, 0, 0), (0, 1, 0), (0, 0, 1),
    (2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1),
    (3, 0, 0), (0, 3, 0), (0, 0, 3), (2, 1, 0), (2, 0, 1), (0, 2, 1), (1, 2, 0), (1, 0, 2), (0, 1, 2), (1, 1, 1),
    (4, 0, 0), (0, 4, 0), (0, 0, 4), (3, 1, 0), (3, 0, 1), (1, 3, 0), (0, 3, 1), (1, 0, 3), (0, 1, 3),
    (2, 2, 0), (2, 0, 2), (0, 2, 2), (2, 1, 1), (1, 2, 1), (1, 1, 2),
]
TYPE_MAP: Dict[Tuple[int, int, int], int] = {t: i + 1 for i, t in enumerate(WFX_TYPES)}

ELEM_SYM = [
    "Bq", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca", "Sc",
    "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge",
    "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc",
    "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe",
    "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os",
    "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr",
    "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf",
    "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt",
    "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
]


def _elem_sym(z: int) -> str:
    return ELEM_SYM[z] if 0 <= z < len(ELEM_SYM) else f"E{z}"


def _declare_potential(h5_path: str, wfx_path: str) -> None:
    """Where the HDF5 file records a potential in the one-electron operator beside the nuclear attraction (an ECP,
    pseudopotential or model potential, with or without core electrons, or an embedding fragment), declare the pair
    density unavailable in the WFX file and name the potential in <AIM Potential Family>, so that no reader computes a
    basin interaction energy."""
    with h5py.File(h5_path, "r") as fi:
        if "AIM_POTENTIAL" not in fi.attrs:
            return
        potential = int(fi.attrs["AIM_POTENTIAL"])
        desym = "DESYM_" if int(fi.attrs["NSYM"]) > 1 else ""
        atoms = list(zip(fi[desym + "CENTER_ATNUMS"][:], fi[desym + "CENTER_CHARGES"][:],
                         fi[desym + "CENTER_AIM_ECP"][:]))
    with open(wfx_path, encoding="utf-8") as fr:
        text = fr.read()
    block = []
    if "<AIM Pair Density Unavailable>" not in text:
        block += ["<AIM Pair Density Unavailable>", " 1", "</AIM Pair Density Unavailable>"]
    if potential == 1:
        block.append("<AIM Potential Family>")
        for i, (z, charge, ecp) in enumerate(atoms, 1):
            family = "SGP-ECP ECP" if ecp else ("GHOST none" if charge == 0 else "ALL ALLELECTRON")
            block.append(f" {i} {_elem_sym(int(z))} {family} {float(z):.4f} {float(charge):.4f}")
        block.append("</AIM Potential Family>")
    head, end, tail = text.rpartition("<End of WFX File>")
    with open(wfx_path, "w", encoding="utf-8") as fw:
        fw.write(head + "".join(line + "\n" for line in block) + end + tail)


def dblfac(n: int) -> float:
    if n <= 1:
        return 1.0
    res = 1.0
    for k in range(n, 1, -2):
        res *= float(k)
    return res


def c_ind3(ix: int, iy: int, iz: int) -> int:
    return (iy + iz) * (iy + iz + 1) // 2 + iz


def mul_abelian(isym1: int, isym2: int) -> int:
    """1-based Abelian D2h subgroup multiplication table matching OpenMolcas Mul(a,b)."""
    return ((isym1 - 1) ^ (isym2 - 1)) + 1


def clebsch_gordan_10(s2: float, s1: float, ms: float = 0.0) -> float:
    """Exact Clebsch-Gordan <s2, ms; 1, 0 | s1, ms> for ΔS in {-1, 0, +1}."""
    ds = round(s1 - s2)
    if abs(s1 - s2 - ds) > 1e-9 or abs(ds) > 1:
        return 0.0
    if ds == 0:
        if s1 < 0.5 or abs(ms) < 1e-12:
            return 0.0
        return ms / math.sqrt(s1 * (s1 + 1.0))
    elif ds == 1:
        # s1 = s2 + 1: <s2, m; 1, 0 | s2+1, m> = sqrt(((s2+1)^2 - m^2) / ((s2+1)(2*s2+1)))
        num = (s2 + 1.0) ** 2 - ms ** 2
        den = (s2 + 1.0) * (2.0 * s2 + 1.0)
        return math.sqrt(max(0.0, num / den))
    else:
        # s1 = s2 - 1: <s2, m; 1, 0 | s2-1, m> = -sqrt((s2^2 - m^2) / (s2*(2*s2+1)))
        num = s2 ** 2 - ms ** 2
        den = s2 * (2.0 * s2 + 1.0)
        return -math.sqrt(max(0.0, num / den))


def real_spherical_coeffs(l: int, cspf: bool = False) -> Dict[int, List[Tuple[Tuple[int, int, int], float]]]:
    """Exact replica of OpenMolcas Real_Spherical (Recurse + Ladder + NrmSph)."""
    p_prev2 = None
    p_prev1 = None
    p_cur: Dict[int, np.ndarray] = {}
    for n in range(0, l + 1):
        nt = (n + 1) * (n + 2) // 2
        p_cur = {m: np.zeros(nt, dtype=float) for m in range(-n, n + 1)}
        if n == 0:
            p_cur[0][0] = 1.0
        else:
            f1 = (2.0 * n - 1.0) / float(n)
            n1 = n - 1
            for ix in range(n1, -1, -1):
                for iy in range(n1 - ix, -1, -1):
                    iz = n1 - ix - iy
                    p_cur[0][c_ind3(ix, iy, iz + 1)] += f1 * p_prev1[c_ind3(ix, iy, iz)]
            if n >= 2:
                f2 = (n - 1.0) / float(n)
                n0 = n - 2
                for ix in range(n0, -1, -1):
                    for iy in range(n0 - ix, -1, -1):
                        iz = n0 - ix - iy
                        v = f2 * p_prev2[c_ind3(ix, iy, iz)]
                        p_cur[0][c_ind3(ix + 2, iy, iz)] -= v
                        p_cur[0][c_ind3(ix, iy + 2, iz)] -= v
                        p_cur[0][c_ind3(ix, iy, iz + 2)] -= v
        for m in range(0, n):
            mp, mm = m + 1, -(m + 1)
            fact = 1.0 / (2.0 * math.sqrt(n * (n + 1) - m * (m - 1)))
            for ix in range(n, -1, -1):
                for iy in range(n - ix, -1, -1):
                    iz = n - ix - iy
                    c0 = p_cur[m][c_ind3(ix, iy, iz)]
                    cm = p_cur[-m][c_ind3(ix, iy, iz)] if m != 0 else 0.0
                    if iz >= 1:
                        p_cur[mp][c_ind3(ix + 1, iy, iz - 1)] += fact * iz * c0
                    if ix >= 1:
                        p_cur[mp][c_ind3(ix - 1, iy, iz + 1)] -= fact * ix * c0
                    if m != 0:
                        if iz >= 1:
                            p_cur[mp][c_ind3(ix, iy + 1, iz - 1)] -= fact * iz * cm
                        if iy >= 1:
                            p_cur[mp][c_ind3(ix, iy - 1, iz + 1)] += fact * iy * cm
                    if iz >= 1:
                        p_cur[mm][c_ind3(ix, iy + 1, iz - 1)] += fact * iz * c0
                    if iy >= 1:
                        p_cur[mm][c_ind3(ix, iy - 1, iz + 1)] -= fact * iy * c0
                    if m != 0:
                        if iz >= 1:
                            p_cur[mm][c_ind3(ix + 1, iy, iz - 1)] += fact * iz * cm
                        if ix >= 1:
                            p_cur[mm][c_ind3(ix - 1, iy, iz + 1)] -= fact * ix * cm
            if cspf and ((m + 1) % 2 != 0):
                p_cur[mp] *= -1.0
                p_cur[mm] *= -1.0
        p_prev2 = p_prev1
        p_prev1 = p_cur[0].copy()

    for m in range(-l, l + 1):
        rmax = float(np.max(np.abs(p_cur[m])))
        p_cur[m][np.abs(p_cur[m]) < 1e-12 * rmax] = 0.0
        tmp = 0.0
        for ijx in range(2 * l, -1, -2):
            for ijy in range(2 * l - ijx, -1, -2):
                ijz = 2 * l - ijx - ijy
                df = dblfac(ijx - 1) * dblfac(ijy - 1) * dblfac(ijz - 1)
                t = 0.0
                for ix in range(min(l, ijx), max(0, ijx - l) - 1, -1):
                    jx = ijx - ix
                    for iy in range(min(l - ix, ijy), max(0, ijy - l + jx) - 1, -1):
                        jy = ijy - iy
                        iz = l - ix - iy
                        jz = l - jx - jy
                        t += p_cur[m][c_ind3(ix, iy, iz)] * p_cur[m][c_ind3(jx, jy, jz)]
                tmp += df * t
        if tmp > 0.0:
            p_cur[m] /= math.sqrt(tmp)

    out: Dict[int, List[Tuple[Tuple[int, int, int], float]]] = {}
    for m in range(-l, l + 1):
        terms = []
        for ix in range(l, -1, -1):
            for iy in range(l - ix, -1, -1):
                iz = l - ix - iy
                val = float(p_cur[m][c_ind3(ix, iy, iz)])
                if abs(val) > 0.0:
                    terms.append(((ix, iy, iz), val))
        out[m] = terms
    return out


def ov1d(la: int, lb: int, xa: float, xb: float, a: float, b: float) -> float:
    p = a + b
    px = (a * xa + b * xb) / p
    dxa, dxb = px - xa, px - xb
    pref = math.exp(-a * b * (xa - xb) ** 2 / p) * math.sqrt(math.pi / p)
    tot = 0.0
    for ia in range(la + 1):
        ca = math.comb(la, ia) * (dxa ** (la - ia))
        for ib in range(lb + 1):
            if (ia + ib) % 2 == 0:
                cb = math.comb(lb, ib) * (dxb ** (lb - ib))
                k = (ia + ib) // 2
                tot += ca * cb * dblfac(2 * k - 1) / ((2.0 * p) ** k)
    return pref * tot


def kin1d(la: int, lb: int, xa: float, xb: float, a: float, b: float) -> float:
    val = b * (2 * lb + 1) * ov1d(la, lb, xa, xb, a, b) - 2.0 * (b ** 2) * ov1d(la, lb + 2, xa, xb, a, b)
    if lb >= 2:
        val -= 0.5 * lb * (lb - 1) * ov1d(la, lb - 2, xa, xb, a, b)
    return val


def compute_primitive_overlap_and_kinetic(
    coords: np.ndarray, prim_list: List[Tuple[int, int, float]]
) -> Tuple[np.ndarray, np.ndarray]:
    nprim = len(prim_list)
    S_prim = np.zeros((nprim, nprim), dtype=float)
    T_prim = np.zeros((nprim, nprim), dtype=float)
    for i, (ci, ti, ai) in enumerate(prim_list):
        lxi, lyi, lzi = WFX_TYPES[ti - 1]
        ri = coords[ci - 1]
        for j in range(i + 1):
            cj, tj, aj = prim_list[j]
            lxj, lyj, lzj = WFX_TYPES[tj - 1]
            rj = coords[cj - 1]
            sx = ov1d(lxi, lxj, ri[0], rj[0], ai, aj)
            sy = ov1d(lyi, lyj, ri[1], rj[1], ai, aj)
            sz = ov1d(lzi, lzj, ri[2], rj[2], ai, aj)
            S_prim[i, j] = S_prim[j, i] = sx * sy * sz
            tx = kin1d(lxi, lxj, ri[0], rj[0], ai, aj) * sy * sz
            ty = sx * kin1d(lyi, lyj, ri[1], rj[1], ai, aj) * sz
            tz = sx * sy * kin1d(lzi, lzj, ri[2], rj[2], ai, aj)
            T_prim[i, j] = T_prim[j, i] = tx + ty + tz
    return S_prim, T_prim


def unpack_sym_blocks(flat_arr: np.ndarray, isy12: int, nbas: np.ndarray) -> np.ndarray:
    nsym = len(nbas)
    nbast = int(np.sum(nbas))
    full = np.zeros((nbast, nbast), dtype=float)
    offs = np.zeros(nsym, dtype=int)
    for s in range(1, nsym):
        offs[s] = offs[s - 1] + nbas[s - 1]
    pos = 0
    for isym1 in range(1, nsym + 1):
        isym2 = mul_abelian(isy12, isym1)
        nb1 = int(nbas[isym1 - 1])
        nb2 = int(nbas[isym2 - 1])
        if nb1 * nb2 > 0:
            blk = flat_arr[pos:pos + nb1 * nb2].reshape((nb1, nb2), order="F")
            full[offs[isym1 - 1]:offs[isym1 - 1] + nb1, offs[isym2 - 1]:offs[isym2 - 1] + nb2] = blk
            pos += nb1 * nb2
    return full


def fmt_floats(vals: np.ndarray, per_line: int = 5) -> str:
    flat = np.asarray(vals, dtype=float).ravel()
    lines = []
    for i in range(0, len(flat), per_line):
        chunk = flat[i:i + per_line]
        lines.append(" " + " ".join(f"{v:23.15E}" for v in chunk))
    return "\n".join(lines)


def fmt_ints(vals: List[int], per_line: int = 5) -> str:
    lines = []
    for i in range(0, len(vals), per_line):
        chunk = vals[i:i + per_line]
        lines.append(" " + " ".join(f"{int(v):8d}" for v in chunk))
    return "\n".join(lines)


def expand_desym_orbitals(bf_ids, prim_ids, prims, C_desym):
    """Unfold OpenMolcas basis functions into unnormalized Cartesian primitives."""
    # Radial Nrmlz normalization per (cid, lang, ibas) shell
    shells: Dict[Tuple[int, int, int], List[Tuple[float, float]]] = {}
    for k in range(len(prims)):
        cid, lang, ibas = int(prim_ids[k, 0]), int(prim_ids[k, 1]), int(prim_ids[k, 2])
        shells.setdefault((cid, lang, ibas), []).append((float(prims[k, 0]), float(prims[k, 1])))

    twop34 = (2.0 * math.pi) ** (-0.75)
    norm_shells: Dict[Tuple[int, int, int], List[Tuple[float, float]]] = {}
    for (cid, lang, ibas), exps_cffs in shells.items():
        exps = np.array([x[0] for x in exps_cffs], dtype=float)
        cffs = np.array([x[1] for x in exps_cffs], dtype=float)
        kp = len(exps)
        srad = np.ones((kp, kp), dtype=float)
        pwr = lang + 1.5
        for a in range(kp):
            for b in range(a):
                srad[a, b] = srad[b, a] = (math.sqrt(exps[a] * exps[b]) / (0.5 * (exps[a] + exps[b]))) ** pwr
        ncon = 1.0 / math.sqrt(max(1e-30, float(cffs @ srad @ cffs)))
        q = twop34 * (4.0 * exps) ** (0.5 * lang + 0.75)
        norm_shells[(cid, lang, ibas)] = list(zip(exps.tolist(), (cffs * ncon * q).tolist()))

    sph_cache = {l: real_spherical_coeffs(l, False) for l in range(5)}
    prim_list: List[Tuple[int, int, float]] = []
    T_rows: List[Tuple[int, int, float]] = []
    for idx_ao in range(len(bf_ids)):
        cid, ibas, ltag, mtag = [int(x) for x in bf_ids[idx_ao]]
        lang = abs(ltag)
        if ltag >= 0:
            ang_terms = sph_cache[lang][mtag]
        else:
            mpl = mtag + lang
            lyz = int((math.sqrt(8 * mpl + 1) - 1) // 2)
            lz = mpl - lyz * (lyz + 1) // 2
            ly = lyz - lz
            lx = lang - lyz
            ang_terms = [((lx, ly, lz), 1.0)]
        for alpha, crad in norm_shells[(cid, lang, ibas)]:
            for lxyz, wang in ang_terms:
                tcode = TYPE_MAP[lxyz]
                weight = crad * wang
                found_k = -1
                for k_idx, (c0, t0, a0) in enumerate(prim_list):
                    if c0 == cid and t0 == tcode and abs(a0 - alpha) <= 1e-11 * max(1.0, alpha):
                        found_k = k_idx
                        break
                if found_k < 0:
                    found_k = len(prim_list)
                    prim_list.append((cid, tcode, alpha))
                T_rows.append((found_k, idx_ao, weight))

    nprim_wfx = len(prim_list)
    T_prim_desym = np.zeros((nprim_wfx, len(bf_ids)), dtype=float)
    for r, c, w in T_rows:
        T_prim_desym[r, c] += w
    return prim_list, T_prim_desym @ C_desym



def export_scf_h5_to_wfx(scf_h5, out_wfx):
    """Export a restricted or unrestricted SCF density in AIM-WFX-3.0 .wfx form."""
    with h5py.File(scf_h5, "r") as fi:
        module = fi.attrs["MOLCAS_MODULE"].decode().strip() if isinstance(fi.attrs["MOLCAS_MODULE"], (bytes, np.bytes_)) else str(fi.attrs["MOLCAS_MODULE"]).strip()
        model = fi.attrs["ORBITAL_TYPE"].decode().strip() if isinstance(fi.attrs["ORBITAL_TYPE"], (bytes, np.bytes_)) else str(fi.attrs["ORBITAL_TYPE"]).strip()
        if module != "SCF" or (not model.endswith("-RHF") and not model.endswith("-UHF")):
            raise ValueError(f"Unsupported SCF checkpoint type: {module} / {model}")
        nbas = np.asarray(fi.attrs["NBAS"], dtype=int)
        nbf = int(nbas.sum())
        desym = "DESYM_" if int(fi.attrs["NSYM"]) > 1 else ""
        coords = fi[desym + "CENTER_COORDINATES"][:]
        atnums = fi[desym + "CENTER_ATNUMS"][:]
        charges = fi[desym + "CENTER_CHARGES"][:]
        bf_ids = fi[desym + "BASIS_FUNCTION_IDS"][:]
        to_cartesian_centers = (
            fi["DESYM_MATRIX"][:].reshape((nbf, nbf), order="F") if desym else np.eye(nbf)
        )
        S_so = unpack_sym_blocks(fi["AO_OVERLAP_MATRIX"][:], 1, nbas)
        energy = float(fi["ENERGY"][()])
        prim_ids = fi["PRIMITIVE_IDS"][:]
        prims_raw = fi["PRIMITIVES"][:]

        if model.endswith("-RHF"):
            occ_all = np.asarray(fi["MO_OCCUPATIONS"][:], dtype=float)
            if not np.all((np.abs(occ_all) < 1e-10) | (np.abs(occ_all - 2.0) < 1e-10)):
                raise ValueError("expected zero or double occupation in the restricted SCF checkpoint")
            used = occ_all > 1e-10
            if not np.any(used):
                raise ValueError("the SCF checkpoint contains no occupied orbitals")
            C_so = unpack_sym_blocks(fi["MO_VECTORS"][:], 1, nbas)[:, used]
            gram_error = float(np.max(np.abs(C_so.T @ S_so @ C_so - np.eye(np.count_nonzero(used)))))
            if not np.isfinite(gram_error) or gram_error > 1e-7:
                raise ValueError(f"occupied orbitals fail the OpenMolcas overlap check ({gram_error:.3g})")
            prims, coeff = expand_desym_orbitals(bf_ids, prim_ids, prims_raw, to_cartesian_centers @ C_so)
            occ = occ_all[used]
            energies = np.asarray(fi["MO_ENERGIES"][:], dtype=float)[used]
            spin_types = ["Alpha and Beta"] * len(occ)
            nalpha = int(np.count_nonzero(used))
            nbeta = nalpha
            mult = 1
        else:
            occ_a_all = np.asarray(fi["MO_ALPHA_OCCUPATIONS"][:], dtype=float)
            occ_b_all = np.asarray(fi["MO_BETA_OCCUPATIONS"][:], dtype=float)
            used_a = occ_a_all > 1e-10
            used_b = occ_b_all > 1e-10
            C_a = unpack_sym_blocks(fi["MO_ALPHA_VECTORS"][:], 1, nbas)[:, used_a]
            C_b = unpack_sym_blocks(fi["MO_BETA_VECTORS"][:], 1, nbas)[:, used_b]
            gram_a = float(np.max(np.abs(C_a.T @ S_so @ C_a - np.eye(C_a.shape[1])))) if C_a.shape[1] else 0.0
            gram_b = float(np.max(np.abs(C_b.T @ S_so @ C_b - np.eye(C_b.shape[1])))) if C_b.shape[1] else 0.0
            gram_error = max(gram_a, gram_b)
            if not np.isfinite(gram_error) or gram_error > 1e-7:
                raise ValueError(f"UHF occupied orbitals fail overlap check ({gram_error:.3g})")
            C_comb = np.column_stack([C_a, C_b]) if (C_a.shape[1] + C_b.shape[1]) > 0 else np.zeros((nbf, 0))
            if C_comb.shape[1] == 0:
                raise ValueError("the UHF checkpoint contains no occupied orbitals")
            prims, coeff = expand_desym_orbitals(bf_ids, prim_ids, prims_raw, to_cartesian_centers @ C_comb)
            occ = np.concatenate([occ_a_all[used_a], occ_b_all[used_b]])
            ene_a = np.asarray(fi["MO_ALPHA_ENERGIES"][:], dtype=float)[used_a]
            ene_b = np.asarray(fi["MO_BETA_ENERGIES"][:], dtype=float)[used_b]
            energies = np.concatenate([ene_a, ene_b])
            spin_types = (["Alpha"] * int(np.count_nonzero(used_a))) + (["Beta"] * int(np.count_nonzero(used_b)))
            nalpha = int(round(float(np.sum(occ_a_all[used_a]))))
            nbeta = int(round(float(np.sum(occ_b_all[used_b]))))
            mult = abs(nalpha - nbeta) + 1

    nocc = len(occ)
    nelec = int(round(float(np.sum(occ))))
    centers, types, exponents = zip(*prims)
    overlap, kinetic = compute_primitive_overlap_and_kinetic(coords, prims)
    if model.endswith("-RHF"):
        primitive_gram_error = float(np.max(np.abs(coeff.T @ overlap @ coeff - np.eye(nocc))))
    else:
        na_cnt = sum(1 for s in spin_types if s == "Alpha")
        nb_cnt = nocc - na_cnt
        err_a = float(np.max(np.abs(coeff[:, :na_cnt].T @ overlap @ coeff[:, :na_cnt] - np.eye(na_cnt)))) if na_cnt else 0.0
        err_b = float(np.max(np.abs(coeff[:, na_cnt:].T @ overlap @ coeff[:, na_cnt:] - np.eye(nb_cnt)))) if nb_cnt else 0.0
        primitive_gram_error = max(err_a, err_b)
    if not np.isfinite(primitive_gram_error) or primitive_gram_error > 1e-7:
        raise ValueError(f"expanded occupied orbitals fail the primitive overlap check ({primitive_gram_error:.3g})")
    kinetic_energy = float(np.einsum("i,pi,pq,qi->", occ, coeff, kinetic, coeff, optimize=True))
    if not np.isfinite(kinetic_energy) or kinetic_energy <= 0:
        raise ValueError("the exported orbitals do not have a positive kinetic energy")
    sections = {
        "Title": f"OpenMolcas {model} expanded wavefunction",
        "Keywords": "GTO",
        "Number of Nuclei": str(len(coords)),
        "Number of Primitives": str(len(prims)),
        "Number of Occupied Molecular Orbitals": str(nocc),
        "Number of Perturbations": "0",
        "Net Charge": f"{np.sum(charges) - nelec:.16e}",
        "Number of Electrons": str(nelec),
        "Number of Alpha Electrons": str(nalpha),
        "Number of Beta Electrons": str(nbeta),
        "Electronic Spin Multiplicity": str(mult),
        "Model": model,
        "Nuclear Names": "\n".join(f"{_elem_sym(int(z))}{i}" for i, z in enumerate(atnums, 1)),
        "Atomic Numbers": fmt_ints(atnums),
        "Nuclear Charges": fmt_floats(charges),
        "Nuclear Cartesian Coordinates": "\n".join(" ".join(f"{x:.16e}" for x in r) for r in coords),
        "Primitive Centers": fmt_ints(centers),
        "Primitive Types": fmt_ints(types),
        "Primitive Exponents": fmt_floats(exponents),
        "Molecular Orbital Occupation Numbers": fmt_floats(occ),
        "Molecular Orbital Energies": fmt_floats(energies),
        "Molecular Orbital Spin Types": "\n".join(spin_types),
        "Molecular Orbital Primitive Coefficients": "\n".join(
            f"<MO Number>\n{i + 1}\n</MO Number>\n{fmt_floats(coeff[:, i])}" for i in range(nocc)
        ),
        "Energy = T + Vne + Vee + Vnn": f"{energy:.16e}",
        "Virial Ratio (-V/T)": f"{1.0 - energy / kinetic_energy:.16e}",
    }
    os.makedirs(os.path.dirname(os.path.abspath(out_wfx)), exist_ok=True)
    with open(out_wfx, "w", encoding="ascii") as out:
        for tag, body in sections.items():
            out.write(f"<{tag}>\n{body}\n</{tag}>\n")
        out.write("<AIM Extended WFX Version>\n AIM-WFX-3.0 OPENMOLCAS\n</AIM Extended WFX Version>\n")
        if model.startswith("DFT") or ("-" in model and not model.startswith("SCF")):
            out.write("<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n")
        out.write("<End of WFX File>\n")
    _declare_potential(scf_h5, out_wfx)
    return {
        "path": os.fspath(out_wfx), "model": model, "electrons": nelec,
        "occupied_orbitals": nocc, "primitives": len(prims), "energy_hartree": energy,
        "occupied_overlap_error": gram_error,
        "primitive_overlap_error": primitive_gram_error, "kinetic_energy_hartree": kinetic_energy,
    }


def export_rasscf_h5_to_wfx(rasscf_h5: str, out_wfx: str) -> Dict:
    """Export a standalone OpenMolcas $Project.rasscf.h5 checkpoint into AIM-WFX-3.0 / PGA-WFX-2.0 .wfx."""
    with h5py.File(rasscf_h5, "r") as fi:
        nsym = int(fi.attrs["NSYM"])
        nbas = np.asarray(fi.attrs["NBAS"], dtype=int)
        nbast = int(np.sum(nbas))
        mult = int(fi.attrs.get("SPINMULT", 1))
        nroots = int(fi.attrs.get("NROOTS", 1))
        weights = np.asarray(fi.attrs.get("STATE_WEIGHT", np.full(nroots, 1.0 / nroots)), dtype=float)
        if len(weights) < nroots:
            weights = np.full(nroots, 1.0 / nroots)

        desym = "DESYM_" if nsym > 1 else ""
        coords = np.asarray(fi[desym + "CENTER_COORDINATES"][:], dtype=float)
        atnums = np.asarray(fi[desym + "CENTER_ATNUMS"][:], dtype=int)
        charges = np.asarray(fi[desym + "CENTER_CHARGES"][:], dtype=float)
        bf_ids = np.asarray(fi[desym + "BASIS_FUNCTION_IDS"][:], dtype=int)
        sm = np.asarray(fi["DESYM_MATRIX"][:], dtype=float).reshape((nbast, nbast), order="F") if nsym > 1 else np.eye(nbast)

        prim_ids = np.asarray(fi["PRIMITIVE_IDS"][:], dtype=int)
        prims_raw = np.asarray(fi["PRIMITIVES"][:], dtype=float)
        C_so = unpack_sym_blocks(np.asarray(fi["MO_VECTORS"][:], dtype=float), 1, nbas)
        C_desym = sm @ C_so
        prim_list, C_prim = expand_desym_orbitals(bf_ids, prim_ids, prims_raw, C_desym)
        nprim_wfx = len(prim_list)

        S_prim, Tkin_prim = compute_primitive_overlap_and_kinetic(coords, prim_list)
        mo_ovlp_err = float(np.max(np.abs(C_prim.T @ S_prim @ C_prim - np.eye(nbast))))
        Tkin_mo = C_prim.T @ Tkin_prim @ C_prim

        tp_raw = [x.decode("utf-8") if isinstance(x, (bytes, np.bytes_)) else str(x) for x in fi["MO_TYPEINDICES"][:]]
        orb_ene = np.asarray(fi["MO_ENERGIES"][:], dtype=float) if "MO_ENERGIES" in fi else np.zeros(nbast, dtype=float)
        energies = np.asarray(fi["ROOT_ENERGIES"][:], dtype=float)

        inact_idx = [idx for idx, t in enumerate(tp_raw) if t.strip() in ("F", "I")]
        act_idx = [idx for idx, t in enumerate(tp_raw) if t.strip() in ("1", "2", "3")]
        nac = len(act_idx)

        d_act_all = np.asarray(fi["DENSITY_MATRIX"][:], dtype=float)
        # h5py reads Fortran [NAC, NAC, lRoots] as [lRoots, NAC, NAC] (with transposed inner matrix)
        D_ci_mo: Dict[int, np.ndarray] = {}
        for r in range(nroots):
            D_r = np.zeros((nbast, nbast), dtype=float)
            for p in inact_idx:
                D_r[p, p] = 2.0
            if nac > 0:
                d_sub = d_act_all[r].T
                d_sub = 0.5 * (d_sub + d_sub.T)
                D_r[np.ix_(act_idx, act_idx)] = d_sub
            D_ci_mo[r + 1] = D_r

        efield = np.asarray(fi.attrs["EXT_EFIELD"], dtype=float) if "EXT_EFIELD" in fi.attrs else np.zeros(3)
        efg = np.asarray(fi.attrs["EXT_EFG"], dtype=float) if "EXT_EFG" in fi.attrs else np.zeros(6)
        bfield = np.zeros(3)

    nelec = int(round(float(np.trace(D_ci_mo[1]))))
    nalpha = (nelec + mult - 1) // 2
    nbeta = nelec - nalpha
    net_chg = float(np.sum(charges) - nelec)

    evals, U_no = np.linalg.eigh(-D_ci_mo[1])
    no_occ_all = np.where(np.abs(-evals) < 1e-15, 0.0, -evals)
    no_cnt = max(1, int(np.sum(no_occ_all > 1e-12)))
    no_occ = no_occ_all[:no_cnt]
    C_prim_no = C_prim @ U_no[:, :no_cnt]
    no_ene = np.diag(U_no[:, :no_cnt].T @ np.diag(orb_ene) @ U_no[:, :no_cnt])

    T1_kin = float(np.sum(Tkin_mo * D_ci_mo[1]))
    virial1 = -(float(energies[0]) - T1_kin) / T1_kin if abs(T1_kin) > 1e-12 else 2.0

    prefix = {1: "S", 2: "D", 3: "T", 4: "Q"}.get(mult, f"{mult}M")
    st_labels = [f"{prefix}{r + 1}" for r in range(nroots)]

    out_lines = [
        "<Title>",
        " OpenMolcas RASSCF Expanded Wavefunction (AIM-WFX-3.0 / PGA-WFX-2.0)",
        "</Title>",
        "<Keywords>",
        " GTO",
        "</Keywords>",
        "<Number of Nuclei>",
        f" {len(atnums)}",
        "</Number of Nuclei>",
        "<Number of Primitives>",
        f" {nprim_wfx}",
        "</Number of Primitives>",
        "<Number of Occupied Molecular Orbitals>",
        f" {no_cnt}",
        "</Number of Occupied Molecular Orbitals>",
        "<Number of Perturbations>",
        " 0",
        "</Number of Perturbations>",
        "<Net Charge>",
        f" {net_chg:23.15E}",
        "</Net Charge>",
        "<Number of Electrons>",
        f" {nelec}",
        "</Number of Electrons>",
        "<Number of Alpha Electrons>",
        f" {nalpha}",
        "</Number of Alpha Electrons>",
        "<Number of Beta Electrons>",
        f" {nbeta}",
        "</Number of Beta Electrons>",
        "<Electronic Spin Multiplicity>",
        f" {mult}",
        "</Electronic Spin Multiplicity>",
        "<Model>",
        " SA-RASSCF (OpenMolcas)",
        "</Model>",
        "<Nuclear Names>",
    ] + [f" {_elem_sym(int(z))}{i + 1}" for i, z in enumerate(atnums)] + [
        "</Nuclear Names>",
        "<Atomic Numbers>",
        *[f" {int(z)}" for z in atnums],
        "</Atomic Numbers>",
        "<Nuclear Charges>",
        *[f" {float(q):23.15E}" for q in charges],
        "</Nuclear Charges>",
        "<Nuclear Cartesian Coordinates>",
        *[f" {r[0]:23.15E} {r[1]:23.15E} {r[2]:23.15E}" for r in coords],
        "</Nuclear Cartesian Coordinates>",
        "<Primitive Centers>",
        fmt_ints([p[0] for p in prim_list]),
        "</Primitive Centers>",
        "<Primitive Types>",
        fmt_ints([p[1] for p in prim_list]),
        "</Primitive Types>",
        "<Primitive Exponents>",
        fmt_floats(np.array([p[2] for p in prim_list])),
        "</Primitive Exponents>",
        "<Molecular Orbital Occupation Numbers>",
        fmt_floats(no_occ),
        "</Molecular Orbital Occupation Numbers>",
        "<Molecular Orbital Energies>",
        fmt_floats(no_ene),
        "</Molecular Orbital Energies>",
        "<Molecular Orbital Spin Types>",
        *([" Alpha and Beta"] * no_cnt),
        "</Molecular Orbital Spin Types>",
        "<Molecular Orbital Primitive Coefficients>",
    ]
    for p in range(no_cnt):
        out_lines += ["<MO Number>", f" {p + 1}", "</MO Number>", fmt_floats(C_prim_no[:, p])]
    out_lines += [
        "</Molecular Orbital Primitive Coefficients>",
        "<Energy = T + Vne + Vee + Vnn>",
        f" {float(energies[0]):23.15E}",
        "</Energy = T + Vne + Vee + Vnn>",
        "<Virial Ratio (-V/T)>",
        f" {virial1:23.15E}",
        "</Virial Ratio (-V/T)>",
        "<AIM Extended WFX Version>",
        " AIM-WFX-3.0 OPENMOLCAS",
        "</AIM Extended WFX Version>",
        "<PGA Extended WFX Version>",
        " PGA-WFX-2.0 OPENMOLCAS",
        "</PGA Extended WFX Version>",
        "<Field Sign Convention>",
        " FieldSignConvention: H_int = -mu.E",
        "</Field Sign Convention>",
        "<Extended MO Count>",
        f" {nbast}",
        "</Extended MO Count>",
        "<Extended MO Primitive Coefficients>",
    ]
    for p in range(nbast):
        out_lines += ["<MO Number>", f" {p + 1}", "</MO Number>", fmt_floats(C_prim[:, p])]
    out_lines += [
        "</Extended MO Primitive Coefficients>",
        "<External Electromagnetic Fields>",
        f" {efield[0]:23.15E} {efield[1]:23.15E} {efield[2]:23.15E}",
        f" {bfield[0]:23.15E} {bfield[1]:23.15E} {bfield[2]:23.15E}",
        " " + " ".join(f"{v:23.15E}" for v in efg),
        "</External Electromagnetic Fields>",
        "<State Ensemble Metadata>",
        f" {nroots}",
    ]
    for i in range(nroots):
        out_lines.append(f" {i + 1:4d}  {mult:4d}  {1:4d}  {weights[i]:23.15E}  {float(energies[i]):23.15E}  {st_labels[i]}")
    out_lines += ["</State Ensemble Metadata>", "<State Specific 1-RDMs>"]
    for i in range(1, nroots + 1):
        out_lines += ["<RDM Block>", f" {i}  CI_UNRELAXED", fmt_floats(D_ci_mo[i].ravel(order="C")), "</RDM Block>"]
    out_lines += [
        "</State Specific 1-RDMs>",
        "<State Interaction Matrix Elements>",
        "</State Interaction Matrix Elements>",
        "<End of WFX File>",
    ]
    os.makedirs(os.path.dirname(os.path.abspath(out_wfx)), exist_ok=True)
    with open(out_wfx, "w", encoding="utf-8") as fw:
        fw.write("\n".join(out_lines) + "\n")
    _declare_potential(rasscf_h5, out_wfx)

    return {
        "wfx_file": os.path.abspath(out_wfx),
        "n_nuc": len(atnums),
        "n_prim": nprim_wfx,
        "n_mo": nbast,
        "n_elec": nelec,
        "n_states": nroots,
        "max_mo_overlap_error": mo_ovlp_err,
        "energies_hartree": energies.tolist(),
        "state_labels": st_labels,
    }


def export_h5_to_wfx(
    rassi_h5: str,
    out_wfx: str,
    rasscf_h5: Optional[str] = None,
    mclr_h5: Optional[str] = None,
    efield_override: Optional[List[float]] = None,
    bfield_override: Optional[List[float]] = None,
    efg_override: Optional[List[float]] = None,
) -> Dict:
    with h5py.File(rassi_h5, "r") as fi:
        nsym = int(fi.attrs["NSYM"])
        nbas = np.array(fi.attrs["NBAS"], dtype=int)
        nbast = int(np.sum(nbas))
        nstate = int(fi.attrs["NSTATE"])
        st_mult = np.array(fi.attrs["STATE_SPINMULT"], dtype=int)
        st_irrep = np.array(fi.attrs["STATE_IRREPS"], dtype=int)
        lroot = np.array(fi.attrs["STATE_LROOT"], dtype=int) if "STATE_LROOT" in fi.attrs else np.zeros(nstate, dtype=int)

        if nsym > 1:
            coords = np.array(fi["DESYM_CENTER_COORDINATES"][:], dtype=float)
            atnums = np.array(fi["DESYM_CENTER_ATNUMS"][:], dtype=int)
            charges = np.array(fi["DESYM_CENTER_CHARGES"][:], dtype=float)
            bf_ids = np.array(fi["DESYM_BASIS_FUNCTION_IDS"][:], dtype=int)
            sm = np.array(fi["DESYM_MATRIX"][:], dtype=float).reshape((nbast, nbast), order="F")
        else:
            coords = np.array(fi["CENTER_COORDINATES"][:], dtype=float)
            atnums = np.array(fi["CENTER_ATNUMS"][:], dtype=int)
            charges = np.array(fi["CENTER_CHARGES"][:], dtype=float)
            bf_ids = np.array(fi["BASIS_FUNCTION_IDS"][:], dtype=int)
            sm = np.eye(nbast, dtype=float)

        nnuc = len(atnums)
        prim_ids = np.array(fi["PRIMITIVE_IDS"][:], dtype=int)
        prims = np.array(fi["PRIMITIVES"][:], dtype=float)
        S_ao = unpack_sym_blocks(np.array(fi["AO_OVERLAP_MATRIX"][:], dtype=float), 1, nbas)

        # Reference MO vectors + optional MO energies
        orb_ene = np.zeros(nbast, dtype=float)
        if rasscf_h5 and os.path.exists(rasscf_h5):
            with h5py.File(rasscf_h5, "r") as fr:
                mo_flat = np.array(fr["MO_VECTORS"][:], dtype=float)
                if "MO_ENERGIES" in fr:
                    orb_ene = np.array(fr["MO_ENERGIES"][:], dtype=float)
        elif "REF_MO_VECTORS" in fi:
            mo_flat = np.array(fi["REF_MO_VECTORS"][:], dtype=float)
        elif "MO_ORIGINAL" in fi:
            mo_flat = np.array(fi["MO_ORIGINAL"][0], dtype=float)
        else:
            raise RuntimeError("No MO_VECTORS found; supply --rasscf-h5 or rebuild RASSI with REF_MO_VECTORS.")

        C_so = unpack_sym_blocks(mo_flat, 1, nbas)
        C_desym = sm @ C_so

        prim_list, C_prim = expand_desym_orbitals(bf_ids, prim_ids, prims, C_desym)
        nprim_wfx = len(prim_list)

        S_prim, Tkin_prim = compute_primitive_overlap_and_kinetic(coords, prim_list)
        S_mo = C_prim.T @ S_prim @ C_prim
        Tkin_mo = C_prim.T @ Tkin_prim @ C_prim
        mo_ovlp_err = float(np.max(np.abs(S_mo - np.eye(nbast))))

        # Energies and State Labels
        energies = np.array(fi["SFS_ENERGIES"][:], dtype=float)
        mult_cnt: Dict[int, int] = {}
        st_labels: List[str] = []
        for m in st_mult:
            mult_cnt[int(m)] = mult_cnt.get(int(m), 0) + 1
            prefix = {1: "S", 2: "D", 3: "T", 4: "Q"}.get(int(m), f"{int(m)}M")
            st_labels.append(f"{prefix}{mult_cnt[int(m)]}")
        st_weights = np.full(nstate, 1.0 / nstate, dtype=float)

        # Unpack TDMs, Spin-RDMs, WE-TDMs from RASSI HDF5
        SC_ref = S_ao @ C_so
        tdm_h5 = np.array(fi["SFS_TRANSITION_DENSITIES"][:], dtype=float)
        tsdm_h5 = np.array(fi["SFS_TRANSITION_SPIN_DENSITIES"][:], dtype=float)
        wetdm_h5 = (
            np.array(fi["SFS_WE_TRANSITION_DENSITIES"][:], dtype=float)
            if "SFS_WE_TRANSITION_DENSITIES" in fi
            else np.zeros_like(tdm_h5)
        )

        D_ci_mo: Dict[int, np.ndarray] = {}
        D_spin_mo: Dict[int, np.ndarray] = {}
        TDM_mo: Dict[Tuple[int, int], np.ndarray] = {}
        WETDM_mo: Dict[Tuple[int, int], np.ndarray] = {}

        # Note: Fortran mh5_put_dset(..., [0, iState-1, jState-1]) with iState >= jState
        # maps to h5py C-order index [jState-1, iState-1, :] with jState <= iState!
        for j_idx in range(nstate):
            for i_idx in range(j_idx, nstate):
                isy12 = mul_abelian(int(st_irrep[i_idx]), int(st_irrep[j_idx]))
                raw_tdm = tdm_h5[j_idx, i_idx]
                if np.max(np.abs(raw_tdm)) > 1e-14 or i_idx == j_idx:
                    D_ao = unpack_sym_blocks(raw_tdm, isy12, nbas)
                    D_mo = SC_ref.T @ D_ao @ SC_ref
                    if i_idx == j_idx:
                        D_ci_mo[i_idx + 1] = 0.5 * (D_mo + D_mo.T)
                    elif st_mult[i_idx] == st_mult[j_idx] and np.max(np.abs(D_mo)) > 1e-14:
                        TDM_mo[(j_idx + 1, i_idx + 1)] = D_mo.T

                if i_idx == j_idx and st_mult[i_idx] > 1:
                    raw_tsdm = tsdm_h5[j_idx, i_idx]
                    if np.max(np.abs(raw_tsdm)) > 1e-14:
                        DS_ao = unpack_sym_blocks(raw_tsdm, 1, nbas)
                        DS_mo = SC_ref.T @ DS_ao @ SC_ref
                        D_spin_mo[i_idx + 1] = 0.5 * (DS_mo + DS_mo.T)

                if i_idx != j_idx and abs(int(st_mult[i_idx]) - int(st_mult[j_idx])) == 2:
                    raw_we = wetdm_h5[j_idx, i_idx]
                    if np.max(np.abs(raw_we)) > 1e-14:
                        W_ao = unpack_sym_blocks(raw_we, isy12, nbas)
                        W_mo = SC_ref.T @ W_ao @ SC_ref
                        s1 = 0.5 * (st_mult[i_idx] - 1)
                        s2 = 0.5 * (st_mult[j_idx] - 1)
                        ms_ref = 0.5 if ((st_mult[i_idx] - 1) % 2 != 0) else 0.0
                        fact_we = 1.0 / math.sqrt(float(st_mult[i_idx]))
                        if st_mult[i_idx] == st_mult[j_idx] - 2:
                            fact_we = -fact_we
                        cg_we = fact_we * clebsch_gordan_10(s2, s1, ms_ref)
                        scale_we = -math.sqrt(2.0) * cg_we
                        if np.max(np.abs(scale_we * W_mo)) > 1e-14:
                            WETDM_mo[(j_idx + 1, i_idx + 1)] = scale_we * W_mo.T

        # MCLR Z-vector relaxed 1-RDMs (from rassi.h5 or external mclr.h5)
        D_rlx_mo: Dict[int, np.ndarray] = {}
        if "SFS_MCLR_RELAXED_DENSITIES" in fi and "SFS_MCLR_HAS_RLX" in fi.attrs:
            has_rlx_attr = np.array(fi.attrs["SFS_MCLR_HAS_RLX"], dtype=int)
            sfs_rlx_dset = np.array(fi["SFS_MCLR_RELAXED_DENSITIES"][:], dtype=float)
            for idx in range(nstate):
                if has_rlx_attr[idx] > 0:
                    D_ao = unpack_sym_blocks(sfs_rlx_dset[idx], 1, nbas)
                    D_mo = SC_ref.T @ D_ao @ SC_ref
                    D_rlx_mo[idx + 1] = 0.5 * (D_mo + D_mo.T)
        elif mclr_h5 and os.path.exists(mclr_h5):
            with h5py.File(mclr_h5, "r") as fm:
                rlx_meta = np.array(fm["MCLR_RLX_META"][:], dtype=int)
                rlx_dao = np.array(fm["MCLR_RLX_DAO"][:], dtype=float)
                # Build per-(mult, irrep) root counter if lroot == 0
                grp_cnt: Dict[Tuple[int, int], int] = {}
                for idx in range(nstate):
                    key_g = (int(st_mult[idx]), int(st_irrep[idx]))
                    grp_cnt[key_g] = grp_cnt.get(key_g, 0) + 1
                    r_id = int(lroot[idx]) if int(lroot[idx]) > 0 else grp_cnt[key_g]
                    for k_rlx in range(len(rlx_meta)):
                        if (
                            int(rlx_meta[k_rlx, 0]) == key_g[0]
                            and int(rlx_meta[k_rlx, 1]) == key_g[1]
                            and int(rlx_meta[k_rlx, 2]) == r_id
                        ):
                            D_ao = unpack_sym_blocks(rlx_dao[k_rlx], 1, nbas)
                            D_mo = SC_ref.T @ D_ao @ SC_ref
                            D_rlx_mo[idx + 1] = 0.5 * (D_mo + D_mo.T)
                            break

        # State Interaction Matrix Elements
        # Note: Fortran [NSTATE, NSTATE, 3] -> h5py [3, NSTATE, NSTATE] with symmetric/antisymmetric transpose
        # In prprop.F90: TMP(iState, jState, comp) = PROP(iState, jState, iprop) -> in h5py dset[comp-1, jState-1, iState-1] = PROP(iState, jState)!
        edip = np.transpose(np.array(fi["SFS_EDIPMOM"][:], dtype=float), (0, 2, 1)) if "SFS_EDIPMOM" in fi else None
        veldip = np.transpose(np.array(fi["SFS_VELDIPMOM"][:], dtype=float), (0, 2, 1)) if "SFS_VELDIPMOM" in fi else None
        angmom = np.transpose(np.array(fi["SFS_ANGMOM"][:], dtype=float), (0, 2, 1)) if "SFS_ANGMOM" in fi else None
        amfi = np.transpose(np.array(fi["SFS_AMFIINT"][:], dtype=float), (0, 2, 1)) if "SFS_AMFIINT" in fi else None

        efield = np.array(fi.attrs["EXT_EFIELD"], dtype=float) if "EXT_EFIELD" in fi.attrs else np.zeros(3, dtype=float)
        bfield = np.zeros(3, dtype=float)
        efg = np.array(fi.attrs["EXT_EFG"], dtype=float) if "EXT_EFG" in fi.attrs else np.zeros(6, dtype=float)
        if efield_override is not None:
            efield = np.array(efield_override, dtype=float)
        if bfield_override is not None:
            bfield = np.array(bfield_override, dtype=float)
        if efg_override is not None:
            efg = np.array(efg_override, dtype=float)

    # State 1 Natural Orbitals for Core AIMAll tags
    evals, evecs = np.linalg.eigh(D_ci_mo[1])
    order = np.argsort(evals)[::-1]
    evals = evals[order]
    evecs = evecs[:, order]
    keep = [i for i, v in enumerate(evals) if abs(v) > 1e-12]
    if not keep:
        keep = [0]
    no_occ = np.maximum(0.0, evals[keep])
    U_no = evecs[:, keep]
    no_ene = np.sum((U_no ** 2) * orb_ene[:, None], axis=0)
    C_prim_no = C_prim @ U_no
    no_cnt = len(keep)

    nelec = int(round(float(np.trace(D_ci_mo[1]))))
    mult1 = int(st_mult[0])
    nalpha = (nelec + (mult1 - 1)) // 2
    nbeta = (nelec - (mult1 - 1)) // 2
    net_chg = float(np.sum(charges)) - float(nelec)
    T1_kin = float(np.sum(D_ci_mo[1] * Tkin_mo))
    virial1 = 1.0 - float(energies[0]) / T1_kin if abs(T1_kin) > 1e-14 else 2.0

    # Assemble WFX document
    out_lines: List[str] = []
    out_lines += [
        "<Title>",
        " OpenMolcas Multi-Spin RASSCF/RASSI/MCLR Expanded Wavefunction (PGA-WFX-2.0)",
        "</Title>",
        "<Keywords>",
        " GTO",
        "</Keywords>",
        "<Number of Nuclei>",
        f" {nnuc}",
        "</Number of Nuclei>",
        "<Number of Occupied Molecular Orbitals>",
        f" {no_cnt}",
        "</Number of Occupied Molecular Orbitals>",
        "<Number of Perturbations>",
        " 0",
        "</Number of Perturbations>",
        "<Net Charge>",
        f" {net_chg:23.15E}",
        "</Net Charge>",
        "<Number of Electrons>",
        f" {nelec}",
        "</Number of Electrons>",
        "<Number of Alpha Electrons>",
        f" {nalpha}",
        "</Number of Alpha Electrons>",
        "<Number of Beta Electrons>",
        f" {nbeta}",
        "</Number of Beta Electrons>",
        "<Electronic Spin Multiplicity>",
        f" {mult1}",
        "</Electronic Spin Multiplicity>",
        "<Model>",
        " SA-RASSCF/RASSI (OpenMolcas)",
        "</Model>",
        "<Nuclear Names>",
    ]
    for i, z in enumerate(atnums):
        sym = ELEM_SYM[max(0, min(len(ELEM_SYM) - 1, int(z)))]
        out_lines.append(f" {sym}{i + 1}")
    out_lines.append("</Nuclear Names>")
    out_lines.append("<Atomic Numbers>")
    for z in atnums:
        out_lines.append(f" {int(z)}")
    out_lines.append("</Atomic Numbers>")
    out_lines.append("<Nuclear Charges>")
    for q in charges:
        out_lines.append(f" {float(q):23.15E}")
    out_lines.append("</Nuclear Charges>")
    out_lines.append("<Nuclear Cartesian Coordinates>")
    for r in coords:
        out_lines.append(f" {r[0]:23.15E} {r[1]:23.15E} {r[2]:23.15E}")
    out_lines.append("</Nuclear Cartesian Coordinates>")
    out_lines += [
        "<Number of Primitives>",
        f" {nprim_wfx}",
        "</Number of Primitives>",
        "<Primitive Centers>",
        fmt_ints([p[0] for p in prim_list]),
        "</Primitive Centers>",
        "<Primitive Types>",
        fmt_ints([p[1] for p in prim_list]),
        "</Primitive Types>",
        "<Primitive Exponents>",
        fmt_floats(np.array([p[2] for p in prim_list])),
        "</Primitive Exponents>",
        "<Molecular Orbital Occupation Numbers>",
        fmt_floats(no_occ),
        "</Molecular Orbital Occupation Numbers>",
        "<Molecular Orbital Energies>",
        fmt_floats(no_ene),
        "</Molecular Orbital Energies>",
        "<Molecular Orbital Spin Types>",
    ]
    for _ in range(no_cnt):
        out_lines.append(" Alpha and Beta")
    out_lines.append("</Molecular Orbital Spin Types>")
    out_lines.append("<Molecular Orbital Primitive Coefficients>")
    for p in range(no_cnt):
        out_lines += ["<MO Number>", f" {p + 1}", "</MO Number>", fmt_floats(C_prim_no[:, p])]
    out_lines.append("</Molecular Orbital Primitive Coefficients>")
    out_lines += [
        "<Energy = T + Vne + Vee + Vnn>",
        f" {float(energies[0]):23.15E}",
        "</Energy = T + Vne + Vee + Vnn>",
        "<Virial Ratio (-V/T)>",
        f" {virial1:23.15E}",
        "</Virial Ratio (-V/T)>",
        "<AIM Extended WFX Version>",
        " AIM-WFX-3.0 OPENMOLCAS",
        "</AIM Extended WFX Version>",
        "<PGA Extended WFX Version>",
        " PGA-WFX-2.0 OPENMOLCAS",
        "</PGA Extended WFX Version>",
        "<Field Sign Convention>",
        " FieldSignConvention: H_int = -mu.E",
        "</Field Sign Convention>",
        "<Extended MO Count>",
        f" {nbast}",
        "</Extended MO Count>",
        "<Extended MO Primitive Coefficients>",
    ]
    for p in range(nbast):
        out_lines += ["<MO Number>", f" {p + 1}", "</MO Number>", fmt_floats(C_prim[:, p])]
    out_lines.append("</Extended MO Primitive Coefficients>")
    out_lines += [
        "<External Electromagnetic Fields>",
        f" {efield[0]:23.15E} {efield[1]:23.15E} {efield[2]:23.15E}",
        f" {bfield[0]:23.15E} {bfield[1]:23.15E} {bfield[2]:23.15E}",
        " " + " ".join(f"{v:23.15E}" for v in efg),
        "</External Electromagnetic Fields>",
        "<State Ensemble Metadata>",
        f" {nstate}",
    ]
    for i in range(nstate):
        out_lines.append(
            f" {i + 1:4d}  {int(st_mult[i]):4d}  {int(st_irrep[i]):4d}  "
            f"{st_weights[i]:23.15E}  {float(energies[i]):23.15E}  {st_labels[i]}"
        )
    out_lines.append("</State Ensemble Metadata>")

    out_lines.append("<State Specific 1-RDMs>")
    for i in range(1, nstate + 1):
        out_lines += ["<RDM Block>", f" {i}  CI_UNRELAXED", fmt_floats(D_ci_mo[i].ravel(order="C")), "</RDM Block>"]
        if i in D_rlx_mo:
            out_lines += ["<RDM Block>", f" {i}  ZVEC_RELAXED", fmt_floats(D_rlx_mo[i].ravel(order="C")), "</RDM Block>"]
        if i in D_spin_mo:
            out_lines += ["<RDM Block>", f" {i}  SPIN_DENSITY", fmt_floats(D_spin_mo[i].ravel(order="C")), "</RDM Block>"]
    out_lines.append("</State Specific 1-RDMs>")

    out_lines.append("<Transition 1-RDMs>")
    for (i, j), mat in sorted(TDM_mo.items()):
        out_lines += ["<TDM Block>", f" {i}  {j}  {int(st_mult[i - 1])}", fmt_floats(mat.ravel(order="C")), "</TDM Block>"]
    out_lines.append("</Transition 1-RDMs>")

    out_lines.append("<Spin Transition WE-1-RDMs>")
    for (i, j), mat in sorted(WETDM_mo.items()):
        out_lines += [
            "<WETDM Block>",
            f" {i}  {j}  {int(st_mult[i - 1])}  {int(st_mult[j - 1])}",
            fmt_floats(mat.ravel(order="C")),
            "</WETDM Block>",
        ]
    out_lines.append("</Spin Transition WE-1-RDMs>")

    out_lines.append("<State Interaction Matrix Elements>")
    inv_sqrt3 = 1.0 / math.sqrt(3.0)
    for i in range(nstate):
        for j in range(i, nstate):
            if edip is not None and st_mult[i] == st_mult[j]:
                v3 = edip[:, i, j]
                fnrm = float(np.linalg.norm(v3))
                if i == j or fnrm > 1e-14:
                    out_lines.append(
                        f" {i + 1:4d}  {j + 1:4d}  {'DIPLEN':<12s}  "
                        f"{v3[0]:23.15E}  {v3[1]:23.15E}  {v3[2]:23.15E}  {fnrm:23.15E}"
                    )
            if veldip is not None and i != j and st_mult[i] == st_mult[j]:
                v3 = veldip[:, i, j]
                fnrm = float(np.linalg.norm(v3))
                if fnrm > 1e-14:
                    out_lines.append(
                        f" {i + 1:4d}  {j + 1:4d}  {'DIPVEL':<12s}  "
                        f"{v3[0]:23.15E}  {v3[1]:23.15E}  {v3[2]:23.15E}  {fnrm:23.15E}"
                    )
            if angmom is not None and i != j and st_mult[i] == st_mult[j]:
                v3 = angmom[:, i, j]
                fnrm = float(np.linalg.norm(v3))
                if fnrm > 1e-14:
                    out_lines.append(
                        f" {i + 1:4d}  {j + 1:4d}  {'ANGMOM':<12s}  "
                        f"{v3[0]:23.15E}  {v3[1]:23.15E}  {v3[2]:23.15E}  {fnrm:23.15E}"
                    )
            if amfi is not None and abs(int(st_mult[i]) - int(st_mult[j])) <= 2 and (st_mult[i] + st_mult[j]) > 2:
                v3 = amfi[:, i, j] * inv_sqrt3
                fnrm = float(np.linalg.norm(v3))
                if abs(int(st_mult[i]) - int(st_mult[j])) == 2 or fnrm > 1e-14:
                    out_lines.append(
                        f" {i + 1:4d}  {j + 1:4d}  {'SPNORB_EFF':<12s}  "
                        f"{v3[0]:23.15E}  {v3[1]:23.15E}  {v3[2]:23.15E}  {fnrm:23.15E}"
                    )
    out_lines.append("</State Interaction Matrix Elements>")
    out_lines.append("<End of WFX File>")

    os.makedirs(os.path.dirname(os.path.abspath(out_wfx)), exist_ok=True)
    with open(out_wfx, "w", encoding="utf-8") as fw:
        fw.write("\n".join(out_lines) + "\n")
    _declare_potential(rassi_h5, out_wfx)

    return {
        "wfx_file": os.path.abspath(out_wfx),
        "n_nuc": nnuc,
        "n_prim": nprim_wfx,
        "n_mo": nbast,
        "n_elec": nelec,
        "n_states": nstate,
        "max_mo_overlap_error": mo_ovlp_err,
        "energies_hartree": energies.tolist(),
        "state_labels": st_labels,
        "has_mclr_relaxed_states": sorted(list(D_rlx_mo.keys())),
    }


def export_krgas_h5_to_wfx(
    krgas_h5: str,
    out_wfx: str,
    efield_override: Optional[List[float]] = None,
    bfield_override: Optional[List[float]] = None,
    efg_override: Optional[List[float]] = None,
) -> Dict:
    """Convert OpenMolcas 2c Quaternion KR/KU-SA-GASSCF .krgas.h5 into Spinor PGA-WFX-2.0 .wfx."""
    with h5py.File(krgas_h5, "r") as fi:
        nsym = int(fi.attrs["NSYM"])
        nbas = np.array(fi.attrs["NBAS"], dtype=int)
        nbast = int(np.sum(nbas))
        mk = int(fi.attrs["N_KRAMERS_PAIRS"])
        nsp = int(fi.attrs["N_SPINORS"])
        nfro_p = int(fi.attrs["N_FRO_PAIRS"])
        nish_p = int(fi.attrs["N_ISH_PAIRS"])
        ngas = int(fi.attrs["N_GAS"])
        nact_p = int(fi.attrs["N_ACT_PAIRS"])
        nsec_p = int(fi.attrs["N_SEC_PAIRS"])
        nact_el = int(fi.attrs["N_ACT_ELEC"])
        nroots = int(fi.attrs["N_ROOTS"])

        rel_ham = fi.attrs["RELATIVISTIC_HAMILTONIAN"]
        if isinstance(rel_ham, bytes):
            rel_ham = rel_ham.decode("utf-8").strip()
        krm_mode = fi.attrs["KRAMERS_MODE"]
        if isinstance(krm_mode, bytes):
            krm_mode = krm_mode.decode("utf-8").strip()

        if nsym > 1:
            coords = np.array(fi["DESYM_CENTER_COORDINATES"][:], dtype=float)
            atnums = np.array(fi["DESYM_CENTER_ATNUMS"][:], dtype=int)
            charges = np.array(fi["DESYM_CENTER_CHARGES"][:], dtype=float)
            bf_ids = np.array(fi["DESYM_BASIS_FUNCTION_IDS"][:], dtype=int)
            sm = np.array(fi["DESYM_MATRIX"][:], dtype=float).reshape((nbast, nbast), order="F")
        else:
            coords = np.array(fi["CENTER_COORDINATES"][:], dtype=float)
            atnums = np.array(fi["CENTER_ATNUMS"][:], dtype=int)
            charges = np.array(fi["CENTER_CHARGES"][:], dtype=float)
            bf_ids = np.array(fi["BASIS_FUNCTION_IDS"][:], dtype=int)
            sm = np.eye(nbast, dtype=float)

        nnuc = len(atnums)
        prim_ids = np.array(fi["PRIMITIVE_IDS"][:], dtype=int)
        prims = np.array(fi["PRIMITIVES"][:], dtype=float)

        # Note Fortran writes [nbast, mk] column-major -> h5py reads [mk, nbast]
        C_so = np.array(fi["REF_MO_SO"][:], dtype=float).T
        C_desym = sm @ C_so

        shells: Dict[Tuple[int, int, int], List[Tuple[float, float]]] = {}
        for k in range(len(prims)):
            cid, lang, ibas = int(prim_ids[k, 0]), int(prim_ids[k, 1]), int(prim_ids[k, 2])
            shells.setdefault((cid, lang, ibas), []).append((float(prims[k, 0]), float(prims[k, 1])))

        twop34 = (2.0 * math.pi) ** (-0.75)
        norm_shells: Dict[Tuple[int, int, int], List[Tuple[float, float]]] = {}
        for (cid, lang, ibas), exps_cffs in shells.items():
            exps = np.array([x[0] for x in exps_cffs], dtype=float)
            cffs = np.array([x[1] for x in exps_cffs], dtype=float)
            kp = len(exps)
            srad = np.ones((kp, kp), dtype=float)
            pwr = lang + 1.5
            for a in range(kp):
                for b in range(a):
                    srad[a, b] = srad[b, a] = (math.sqrt(exps[a] * exps[b]) / (0.5 * (exps[a] + exps[b]))) ** pwr
            ncon = 1.0 / math.sqrt(max(1e-30, float(cffs @ srad @ cffs)))
            q = twop34 * (4.0 * exps) ** (0.5 * lang + 0.75)
            norm_shells[(cid, lang, ibas)] = list(zip(exps.tolist(), (cffs * ncon * q).tolist()))

        sph_cache = {l: real_spherical_coeffs(l, False) for l in range(5)}
        prim_list: List[Tuple[int, int, float]] = []
        T_rows: List[Tuple[int, int, float]] = []
        for idx_ao in range(nbast):
            cid, ibas, ltag, mtag = [int(x) for x in bf_ids[idx_ao]]
            lang = abs(ltag)
            if ltag >= 0:
                ang_terms = sph_cache[lang][mtag]
            else:
                mpl = mtag + lang
                lyz = int((math.sqrt(8 * mpl + 1) - 1) // 2)
                lz = mpl - lyz * (lyz + 1) // 2
                ly = lyz - lz
                lx = lang - lyz
                ang_terms = [((lx, ly, lz), 1.0)]
            for alpha, crad in norm_shells[(cid, lang, ibas)]:
                for lxyz, wang in ang_terms:
                    tcode = TYPE_MAP[lxyz]
                    weight = crad * wang
                    found_k = -1
                    for k_idx, (c0, t0, a0) in enumerate(prim_list):
                        if c0 == cid and t0 == tcode and abs(a0 - alpha) <= 1e-11 * max(1.0, alpha):
                            found_k = k_idx
                            break
                    if found_k < 0:
                        found_k = len(prim_list)
                        prim_list.append((cid, tcode, alpha))
                    T_rows.append((found_k, idx_ao, weight))

        nprim_wfx = len(prim_list)
        T_prim_desym = np.zeros((nprim_wfx, nbast), dtype=float)
        for r, c, w in T_rows:
            T_prim_desym[r, c] += w
        C_prim = T_prim_desym @ C_desym

        S_prim, T_prim = compute_primitive_overlap_and_kinetic(coords, prim_list)
        S_mo = C_prim.T @ S_prim @ C_prim
        T_mo = C_prim.T @ T_prim @ C_prim
        mo_ovlp_err = float(np.max(np.abs(S_mo - np.eye(mk))))

        gas_spec = np.array(fi["GAS_SPEC"][:], dtype=int).T  # shape (ngas, 3)
        ext_f = np.array(fi["EXT_FIELDS"][:], dtype=float)
        efield = list(efield_override) if efield_override is not None else ext_f[0:3].tolist()
        bfield = list(bfield_override) if bfield_override is not None else ext_f[3:6].tolist()
        efg = list(efg_override) if efg_override is not None else ext_f[6:12].tolist()

        energies = np.array(fi["ROOT_ENERGIES"][:], dtype=float)
        sa_weights = np.array(fi["SA_WEIGHTS"][:], dtype=float)
        eps_sp = np.array(fi["SPINOR_ENERGIES"][:], dtype=float)
        sa_occ_sp = np.array(fi["SPINOR_SA_OCC"][:], dtype=float)
        raw_lbls = fi["SPINOR_SPACE_LABELS"][:]
        space_lbls = [x.decode("utf-8").strip() if isinstance(x, bytes) else str(x).strip() for x in raw_lbls]

        # Fortran (nsp, nsp) -> h5py (nsp, nsp) transposed
        U_sp = np.array(fi["U_SPINOR_REAL"][:], dtype=float).T + 1j * np.array(fi["U_SPINOR_IMAG"][:], dtype=float).T
        # Fortran (mk, mk, nroots) -> h5py (nroots, mk, mk) with inner (mk, mk) transposed
        D_scal_ci = np.transpose(np.array(fi["D_SCAL_CI"][:], dtype=float), (0, 2, 1))
        D_scal_rlx = np.transpose(np.array(fi["D_SCAL_RLX"][:], dtype=float), (0, 2, 1))
        D_sz_ci = np.transpose(np.array(fi["D_SZ_CI"][:], dtype=float), (0, 2, 1))

        D_sp_ci = np.transpose(
            np.array(fi["D_SPINOR_CI_REAL"][:], dtype=float) + 1j * np.array(fi["D_SPINOR_CI_IMAG"][:], dtype=float),
            (0, 2, 1),
        )
        D_sp_rlx = np.transpose(
            np.array(fi["D_SPINOR_RLX_REAL"][:], dtype=float) + 1j * np.array(fi["D_SPINOR_RLX_IMAG"][:], dtype=float),
            (0, 2, 1),
        )
        tdm_raw = np.array(fi["TDM_SPINOR_REAL"][:], dtype=float) + 1j * np.array(fi["TDM_SPINOR_IMAG"][:], dtype=float)
        # Fortran (nsp, nsp, nroots*nroots) -> h5py (nroots*nroots, nsp, nsp)
        TDM_sp = np.transpose(tdm_raw, (0, 2, 1)).reshape((nroots, nroots, nsp, nsp), order="F")

        dip_unrlx = np.array(fi["DIPOLE_UNRELAXED"][:], dtype=float).T  # (3, nroots)
        dip_rlx = np.array(fi["DIPOLE_RELAXED"][:], dtype=float).T
        dip_tr = np.transpose(
            np.array(fi["DIPOLE_TR_REAL"][:], dtype=float) + 1j * np.array(fi["DIPOLE_TR_IMAG"][:], dtype=float),
            (2, 1, 0),
        )
        ang_tr = np.transpose(
            np.array(fi["ANGMOM_TR_REAL"][:], dtype=float) + 1j * np.array(fi["ANGMOM_TR_IMAG"][:], dtype=float),
            (2, 1, 0),
        )
        spin_tr = np.transpose(
            np.array(fi["SPIN_TR_REAL"][:], dtype=float) + 1j * np.array(fi["SPIN_TR_IMAG"][:], dtype=float),
            (2, 1, 0),
        )
        zeeman_tr = np.transpose(
            np.array(fi["ZEEMAN_TR_REAL"][:], dtype=float) + 1j * np.array(fi["ZEEMAN_TR_IMAG"][:], dtype=float),
            (2, 1, 0),
        )

    nelec = 2 * (nfro_p + nish_p) + nact_el
    nalpha = (nelec + 1) // 2
    nbeta = nelec - nalpha
    mult_wfx = (nalpha - nbeta) + 1
    net_chg = float(np.sum(charges) - nelec)

    evals_no, evecs_no = np.linalg.eigh(-D_scal_ci[0])
    no_occ = -evals_no
    no_occ[np.abs(no_occ) < 1e-15] = 0.0
    nz_idx = np.where(no_occ > 1e-12)[0]
    no_cnt = int(nz_idx[-1] + 1) if len(nz_idx) > 0 else max(1, (nelec + 1) // 2)
    C_prim_no = C_prim @ evecs_no[:, :no_cnt]
    no_ene = np.array([0.5 * (eps_sp[2 * p] + eps_sp[2 * p + 1]) for p in range(no_cnt)], dtype=float)
    T1_kin = float(np.sum(T_mo * D_scal_ci[0]))
    virial1 = -(float(energies[0]) - T1_kin) / T1_kin if abs(T1_kin) > 1e-12 else 2.0

    is_ku = (krm_mode == "KU")
    out_lines = [
        "<Title>",
        f" OpenMolcas 2c Quaternion {krm_mode}-SA-GASSCF Spinor Wavefunction (PGA-WFX-2.0)",
        "</Title>",
        "<Keywords>",
        " GTO",
        "</Keywords>",
        "<Number of Nuclei>",
        f" {nnuc}",
        "</Number of Nuclei>",
        "<Number of Occupied Molecular Orbitals>",
        f" {no_cnt}",
        "</Number of Occupied Molecular Orbitals>",
        "<Number of Perturbations>",
        " 0",
        "</Number of Perturbations>",
        "<Net Charge>",
        f" {net_chg:23.15E}",
        "</Net Charge>",
        "<Number of Electrons>",
        f" {nelec}",
        "</Number of Electrons>",
        "<Number of Alpha Electrons>",
        f" {nalpha}",
        "</Number of Alpha Electrons>",
        "<Number of Beta Electrons>",
        f" {nbeta}",
        "</Number of Beta Electrons>",
        "<Electronic Spin Multiplicity>",
        f" {mult_wfx}",
        "</Electronic Spin Multiplicity>",
        "<Model>",
        f" 2c-{krm_mode}-SA-GASSCF (OpenMolcas)",
        "</Model>",
        "<Nuclear Names>",
    ]
    for i in range(nnuc):
        z = max(0, min(36, int(atnums[i])))
        out_lines.append(f" {ELEM_SYM[z]}{i + 1}")
    out_lines.append("</Nuclear Names>")
    out_lines.append("<Atomic Numbers>")
    for i in range(nnuc):
        out_lines.append(f" {int(atnums[i])}")
    out_lines.append("</Atomic Numbers>")
    out_lines.append("<Nuclear Charges>")
    for i in range(nnuc):
        out_lines.append(f" {charges[i]:23.15E}")
    out_lines.append("</Nuclear Charges>")
    out_lines.append("<Nuclear Cartesian Coordinates>")
    for i in range(nnuc):
        out_lines.append(f" {coords[i, 0]:23.15E} {coords[i, 1]:23.15E} {coords[i, 2]:23.15E}")
    out_lines.append("</Nuclear Cartesian Coordinates>")
    out_lines += [
        "<Number of Primitives>",
        f" {nprim_wfx}",
        "</Number of Primitives>",
        "<Primitive Centers>",
        fmt_ints([p[0] for p in prim_list]),
        "</Primitive Centers>",
        "<Primitive Types>",
        fmt_ints([p[1] for p in prim_list]),
        "</Primitive Types>",
        "<Primitive Exponents>",
        fmt_floats([p[2] for p in prim_list]),
        "</Primitive Exponents>",
        "<Molecular Orbital Occupation Numbers>",
        fmt_floats(no_occ[:no_cnt]),
        "</Molecular Orbital Occupation Numbers>",
        "<Molecular Orbital Energies>",
        fmt_floats(no_ene),
        "</Molecular Orbital Energies>",
        "<Molecular Orbital Spin Types>",
    ]
    for _ in range(no_cnt):
        out_lines.append(" Alpha and Beta")
    out_lines.append("</Molecular Orbital Spin Types>")
    out_lines.append("<Molecular Orbital Primitive Coefficients>")
    for p in range(no_cnt):
        out_lines += ["<MO Number>", f" {p + 1}", "</MO Number>", fmt_floats(C_prim_no[:, p])]
    out_lines.append("</Molecular Orbital Primitive Coefficients>")
    out_lines += [
        "<Energy = T + Vne + Vee + Vnn>",
        f" {float(energies[0]):23.15E}",
        "</Energy = T + Vne + Vee + Vnn>",
        "<Virial Ratio (-V/T)>",
        f" {virial1:23.15E}",
        "</Virial Ratio (-V/T)>",
        "<AIM Extended WFX Version>",
        " AIM-WFX-3.0 OPENMOLCAS",
        "</AIM Extended WFX Version>",
        "<PGA Extended WFX Version>",
        " PGA-WFX-2.0 OPENMOLCAS",
        "</PGA Extended WFX Version>",
        "<Field Sign Convention>",
        " FieldSignConvention: H_int = -mu.E + 1/2 B.(L + g_e S)",
        "</Field Sign Convention>",
        "<Extended MO Count>",
        f" {mk}",
        "</Extended MO Count>",
        "<Extended MO Primitive Coefficients>",
    ]
    for p in range(mk):
        out_lines += ["<MO Number>", f" {p + 1}", "</MO Number>", fmt_floats(C_prim[:, p])]
    out_lines.append("</Extended MO Primitive Coefficients>")
    out_lines += [
        "<External Electromagnetic Fields>",
        f" {efield[0]:23.15E} {efield[1]:23.15E} {efield[2]:23.15E}",
        f" {bfield[0]:23.15E} {bfield[1]:23.15E} {bfield[2]:23.15E}",
        " " + " ".join(f"{v:23.15E}" for v in efg),
        "</External Electromagnetic Fields>",
        "<State Ensemble Metadata>",
        f" {nroots}",
    ]
    for i in range(nroots):
        out_lines.append(
            f" {i + 1:4d}  {0:4d}  {1:4d}  {sa_weights[i]:23.15E}  {float(energies[i]):23.15E}  KR_SP_{i + 1}"
        )
    out_lines.append("</State Ensemble Metadata>")

    out_lines.append("<State Specific 1-RDMs>")
    for i in range(nroots):
        out_lines += ["<RDM Block>", f" {i + 1}  CI_UNRELAXED", fmt_floats(D_scal_ci[i].ravel(order="C")), "</RDM Block>"]
        out_lines += ["<RDM Block>", f" {i + 1}  ZVEC_RELAXED", fmt_floats(D_scal_rlx[i].ravel(order="C")), "</RDM Block>"]
        if np.max(np.abs(D_sz_ci[i])) > 1e-12:
            out_lines += ["<RDM Block>", f" {i + 1}  SPIN_DENSITY", fmt_floats(D_sz_ci[i].ravel(order="C")), "</RDM Block>"]
    out_lines.append("</State Specific 1-RDMs>")

    out_lines.append("<State Interaction Matrix Elements>")
    for i in range(nroots):
        v3 = dip_unrlx[:, i]
        out_lines.append(
            f" {i + 1:4d}  {i + 1:4d}  {'DIPLEN':<12s}  {v3[0]:23.15E}  {v3[1]:23.15E}  {v3[2]:23.15E}  {float(np.linalg.norm(v3)):23.15E}"
        )
        v3r = dip_rlx[:, i]
        out_lines.append(
            f" {i + 1:4d}  {i + 1:4d}  {'DIPLEN_RLX':<12s}  {v3r[0]:23.15E}  {v3r[1]:23.15E}  {v3r[2]:23.15E}  {float(np.linalg.norm(v3r)):23.15E}"
        )
        for j in range(i, nroots):
            if j > i:
                fnrm = float(np.linalg.norm(dip_tr[:, i, j]))
                if fnrm > 1e-14:
                    out_lines.append(
                        f" {i + 1:4d}  {j + 1:4d}  {'DIPLEN':<12s}  "
                        f"{dip_tr[0, i, j].real:23.15E}  {dip_tr[1, i, j].real:23.15E}  {dip_tr[2, i, j].real:23.15E}  {fnrm:23.15E}"
                    )
            for lbl, arr in (("ANGMOM", ang_tr), ("SPIN_S", spin_tr), ("ZEEMAN_1E", zeeman_tr)):
                fnrm = float(np.linalg.norm(arr[:, i, j]))
                if fnrm > 1e-14:
                    out_lines.append(
                        f" {i + 1:4d}  {j + 1:4d}  {lbl:<12s}  "
                        f"{arr[0, i, j].real:23.15E}  {arr[1, i, j].real:23.15E}  {arr[2, i, j].real:23.15E}  {fnrm:23.15E}"
                    )
    out_lines.append("</State Interaction Matrix Elements>")

    out_lines += [
        "<Relativistic 4c and X2C Spinor Blocks>",
        "<Relativistic Hamiltonian>",
        f" {rel_ham}  137.035999084",
        "</Relativistic Hamiltonian>",
        "<Kramers Symmetry Mode>",
        f" {krm_mode}",
        "</Kramers Symmetry Mode>",
        "<GAS Subspace Specification>",
        f" {nfro_p:6d} {nish_p:6d} {ngas:6d} {nact_p:6d} {nsec_p:6d} {nact_el:6d}",
    ]
    for g in range(ngas):
        gp, cmin, cmax = int(gas_spec[g, 0]), int(gas_spec[g, 1]), int(gas_spec[g, 2])
        out_lines.append(f" {g + 1:6d} {gp:6d} {2 * gp:6d} {cmin:6d} {cmax:6d}")
    out_lines += [
        "</GAS Subspace Specification>",
        "<Small Component Primitive Count>",
        " 0",
        "</Small Component Primitive Count>",
        "<Kramers Spinor Count>",
        f" {nsp}",
        "</Kramers Spinor Count>",
        "<Quaternion Kramers Spinor Basis>",
    ]
    for p in range(nsp):
        pair_idx = (p // 2) + 1
        partner_idx = (p + 2) if (p % 2 == 0) else p
        out_lines += [
            "<Spinor>",
            f" {p + 1:4d}  {pair_idx:4d}  {partner_idx:4d}  {space_lbls[p]:<8s}  {eps_sp[p]:23.15E}  {sa_occ_sp[p]:23.15E}",
            "<MO Quaternion Q0 Q1 Q2 Q3>",
        ]
        for q in range(mk):
            q0, q1 = U_sp[2 * q, p].real, U_sp[2 * q, p].imag
            q2, q3 = U_sp[2 * q + 1, p].real, U_sp[2 * q + 1, p].imag
            out_lines.append(f" {q0:23.15E} {q1:23.15E} {q2:23.15E} {q3:23.15E}")
        out_lines += ["</MO Quaternion Q0 Q1 Q2 Q3>", "</Spinor>"]
    out_lines.append("</Quaternion Kramers Spinor Basis>")

    out_lines += ["<Kramers Pair Spinor Count>", f" {mk}", "</Kramers Pair Spinor Count>", "<Kramers Spinor Quaternion Coefficients>"]
    for p in range(mk):
        Qprim = np.zeros((nprim_wfx, 4), dtype=float)
        for q in range(mk):
            Qprim[:, 0] += C_prim[:, q] * U_sp[2 * q, 2 * p].real
            Qprim[:, 1] += C_prim[:, q] * U_sp[2 * q, 2 * p].imag
            Qprim[:, 2] += C_prim[:, q] * U_sp[2 * q + 1, 2 * p].real
            Qprim[:, 3] += C_prim[:, q] * U_sp[2 * q + 1, 2 * p].imag
        out_lines += [
            "<Kramers Pair>",
            f" {p + 1:4d}  {0.5 * (eps_sp[2 * p] + eps_sp[2 * p + 1]):23.15E}  {sa_occ_sp[2 * p] + sa_occ_sp[2 * p + 1]:23.15E}  {0:4d}",
            "<Large Quaternion Q0 Q1 Q2 Q3>",
        ]
        for k in range(nprim_wfx):
            out_lines.append(f" {Qprim[k, 0]:23.15E} {Qprim[k, 1]:23.15E} {Qprim[k, 2]:23.15E} {Qprim[k, 3]:23.15E}")
        out_lines += ["</Large Quaternion Q0 Q1 Q2 Q3>", "</Kramers Pair>"]
    out_lines.append("</Kramers Spinor Quaternion Coefficients>")

    out_lines.append("<Kramers State Specific Spinor 1-RDMs>")
    for i in range(nroots):
        for kind, mat in (("CI_UNRELAXED", D_sp_ci[i]), ("ZVEC_RELAXED", D_sp_rlx[i])):
            out_lines += [
                "<Spinor RDM Block>",
                f" {i + 1}  {kind}  {nsp}",
                "<Real Part>",
                fmt_floats(mat.real.ravel(order="C")),
                "</Real Part>",
                "<Imag Part>",
                fmt_floats(mat.imag.ravel(order="C")),
                "</Imag Part>",
                "</Spinor RDM Block>",
            ]
    out_lines.append("</Kramers State Specific Spinor 1-RDMs>")

    out_lines.append("<Kramers Transition Spinor 1-RDMs>")
    for i in range(nroots):
        for j in range(i + 1, nroots):
            mat = TDM_sp[i, j]
            if float(np.linalg.norm(mat)) > 1e-14:
                out_lines += [
                    "<Spinor TDM Block>",
                    f" {i + 1}  {j + 1}  {nsp}",
                    "<Real Part>",
                    fmt_floats(mat.real.ravel(order="C")),
                    "</Real Part>",
                    "<Imag Part>",
                    fmt_floats(mat.imag.ravel(order="C")),
                    "</Imag Part>",
                    "</Spinor TDM Block>",
                ]
    out_lines += ["</Kramers Transition Spinor 1-RDMs>", "</Relativistic 4c and X2C Spinor Blocks>", "<End of WFX File>"]

    os.makedirs(os.path.dirname(os.path.abspath(out_wfx)), exist_ok=True)
    with open(out_wfx, "w", encoding="utf-8") as fw:
        fw.write("\n".join(out_lines) + "\n")
    _declare_potential(krgas_h5, out_wfx)

    return {
        "wfx_file": os.path.abspath(out_wfx),
        "relativistic_hamiltonian": rel_ham,
        "kramers_mode": krm_mode,
        "n_nuc": nnuc,
        "n_prim": nprim_wfx,
        "n_mo": mk,
        "n_spinor": nsp,
        "n_elec": nelec,
        "n_states": nroots,
        "max_mo_overlap_error": mo_ovlp_err,
        "energies_hartree": energies.tolist(),
    }


def verify_wfx_file(wfx_path: str) -> Dict:
    """Check orbital metrics and electron counts in standard and extended WFX files."""
    with open(wfx_path, "r", encoding="utf-8") as f:
        text = f.read()

    def extract_tag(tag: str) -> str:
        m = re.search(rf"<{re.escape(tag)}>(.*?)</{re.escape(tag)}>", text, re.S)
        if not m:
            raise ValueError(f"Missing required tag <{tag}> in {wfx_path}")
        return m.group(1).strip()

    nelec = int(extract_tag("Number of Electrons"))
    coords = np.fromstring(extract_tag("Nuclear Cartesian Coordinates"), sep=" ").reshape((-1, 3))
    charges = np.fromstring(extract_tag("Nuclear Charges"), sep=" ")
    p_cnt = [int(x) for x in extract_tag("Primitive Centers").split()]
    p_typ = [int(x) for x in extract_tag("Primitive Types").split()]
    p_exp = [float(x) for x in extract_tag("Primitive Exponents").split()]
    prim_list = list(zip(p_cnt, p_typ, p_exp))
    nprim = len(prim_list)

    # Core NOs check
    no_occ = np.fromstring(extract_tag("Molecular Orbital Occupation Numbers"), sep=" ")
    core_mo_body = extract_tag("Molecular Orbital Primitive Coefficients")
    core_mos = re.findall(r"</MO Number>\s*(.*?)(?=<MO Number>|\Z)", core_mo_body, re.S)
    C_core = np.column_stack([np.fromstring(b, sep=" ") for b in core_mos])
    S_prim, _ = compute_primitive_overlap_and_kinetic(coords, prim_list)
    S_core = C_core.T @ S_prim @ C_core
    max_core_ovlp_err = float(np.max(np.abs(S_core - np.eye(len(no_occ)))))
    if "<Extended MO Count>" not in text:
        return {
            "expected_electrons": nelec,
            "integrated_electrons": float(no_occ @ np.diag(S_core)),
            "max_core_overlap_error": max_core_ovlp_err,
        }

    # Extended MOs check
    nmo = int(extract_tag("Extended MO Count"))
    ext_mo_body = extract_tag("Extended MO Primitive Coefficients")
    ext_mos = re.findall(r"</MO Number>\s*(.*?)(?=<MO Number>|\Z)", ext_mo_body, re.S)
    assert len(ext_mos) == nmo, f"Expected {nmo} extended MOs, found {len(ext_mos)}"
    C_ext = np.column_stack([np.fromstring(b, sep=" ") for b in ext_mos])
    assert C_ext.shape == (nprim, nmo)

    S_ext = C_ext.T @ S_prim @ C_ext
    max_ext_ovlp_err = float(np.max(np.abs(S_ext - np.eye(nmo))))

    # Compute analytical primitive dipole integrals <chi_i | r | chi_j> around origin (0,0,0)
    R_prim = np.zeros((3, nprim, nprim), dtype=float)
    for i, (ci, ti, ai) in enumerate(prim_list):
        lxi, lyi, lzi = WFX_TYPES[ti - 1]
        ri = coords[ci - 1]
        for j in range(i + 1):
            cj, tj, aj = prim_list[j]
            lxj, lyj, lzj = WFX_TYPES[tj - 1]
            rj = coords[cj - 1]
            sx0 = ov1d(lxi, lxj, ri[0], rj[0], ai, aj)
            sy0 = ov1d(lyi, lyj, ri[1], rj[1], ai, aj)
            sz0 = ov1d(lzi, lzj, ri[2], rj[2], ai, aj)
            sx1 = ov1d(lxi, lxj + 1, ri[0], rj[0], ai, aj) + rj[0] * sx0
            sy1 = ov1d(lyi, lyj + 1, ri[1], rj[1], ai, aj) + rj[1] * sy0
            sz1 = ov1d(lzi, lzj + 1, ri[2], rj[2], ai, aj) + rj[2] * sz0
            R_prim[0, i, j] = R_prim[0, j, i] = sx1 * sy0 * sz0
            R_prim[1, i, j] = R_prim[1, j, i] = sx0 * sy1 * sz0
            R_prim[2, i, j] = R_prim[2, j, i] = sx0 * sy0 * sz1
    R_mo = np.einsum("ip,xij,jq->xpq", C_ext, R_prim, C_ext)
    nuc_dip = np.einsum("a,ax->x", charges, coords)

    # Parse RDM blocks
    rdm_sec = extract_tag("State Specific 1-RDMs")
    rdm_blocks = re.findall(r"<RDM Block>\s*(\d+)\s+(\S+)\s*(.*?)</RDM Block>", rdm_sec, re.S)
    rdm_traces = {}
    rdm_dipoles = {}
    max_trace_err = 0.0
    for st_s, kind, vals_s in rdm_blocks:
        st_i = int(st_s)
        mat = np.fromstring(vals_s, sep=" ").reshape((nmo, nmo))
        tr = float(np.trace(mat))
        rdm_traces[f"{st_i}:{kind}"] = tr
        if kind in ("CI_UNRELAXED", "ZVEC_RELAXED"):
            max_trace_err = max(max_trace_err, abs(tr - nelec))
            dip = nuc_dip - np.einsum("pq,xpq->x", mat, R_mo)
            rdm_dipoles[f"{st_i}:{kind}"] = dip.tolist()

    # Parse TDM blocks (optional in pure 2c spinor WFX files)
    tdm_dipoles = {}
    if "<Transition 1-RDMs>" in text:
        tdm_sec = extract_tag("Transition 1-RDMs")
        tdm_blocks = re.findall(r"<TDM Block>\s*(\d+)\s+(\d+)\s+(\d+)\s*(.*?)</TDM Block>", tdm_sec, re.S)
        for b_s, k_s, m_s, vals_s in tdm_blocks:
            mat = np.fromstring(vals_s, sep=" ").reshape((nmo, nmo))
            dip = -np.einsum("pq,xpq->x", mat, R_mo)
            tdm_dipoles[f"{int(b_s)}->{int(k_s)}"] = dip.tolist()

    # Parse WETDM blocks (optional in pure 2c spinor WFX files)
    wetdm_norms = {}
    if "<Spin Transition WE-1-RDMs>" in text:
        wetdm_sec = extract_tag("Spin Transition WE-1-RDMs")
        wetdm_blocks = re.findall(r"<WETDM Block>\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*(.*?)</WETDM Block>", wetdm_sec, re.S)
        for b_s, k_s, mb_s, mk_s, vals_s in wetdm_blocks:
            mat = np.fromstring(vals_s, sep=" ").reshape((nmo, nmo))
            wetdm_norms[f"{int(b_s)}->{int(k_s)}"] = float(np.linalg.norm(mat))

    # Parse State Interaction Matrix Elements and cross-check DIPLEN vs RDM/TDM!
    si_sec = extract_tag("State Interaction Matrix Elements")
    max_dip_mismatch = 0.0
    si_elements = {}
    for line in si_sec.splitlines():
        parts = line.split()
        if len(parts) == 7:
            bi, ki, op = int(parts[0]), int(parts[1]), parts[2]
            vec = [float(parts[3]), float(parts[4]), float(parts[5])]
            nrm = float(parts[6])
            si_elements[f"{bi}-{ki}:{op}"] = {"xyz": vec, "norm": nrm}
            if op == "DIPLEN":
                if bi == ki and f"{bi}:CI_UNRELAXED" in rdm_dipoles:
                    ref_d = np.array(rdm_dipoles[f"{bi}:CI_UNRELAXED"])
                    max_dip_mismatch = max(max_dip_mismatch, float(np.max(np.abs(np.array(vec) - ref_d))))
                elif bi < ki and f"{bi}->{ki}" in tdm_dipoles:
                    ref_d = np.array(tdm_dipoles[f"{bi}->{ki}"])
                    max_dip_mismatch = max(max_dip_mismatch, float(np.max(np.abs(np.array(vec) - ref_d))))
            elif op == "DIPLEN_RLX" and bi == ki and f"{bi}:ZVEC_RELAXED" in rdm_dipoles:
                ref_d = np.array(rdm_dipoles[f"{bi}:ZVEC_RELAXED"])
                max_dip_mismatch = max(max_dip_mismatch, float(np.max(np.abs(np.array(vec) - ref_d))))

    # Optional 2-component Kramers Spinor verification
    spinor_check = None
    if "<Quaternion Kramers Spinor Basis>" in text:
        rel_ham = extract_tag("Relativistic Hamiltonian")
        krm_mode = extract_tag("Kramers Symmetry Mode")
        gas_spec_txt = extract_tag("GAS Subspace Specification")
        nsp = int(extract_tag("Kramers Spinor Count"))
        assert nsp == 2 * nmo, f"Expected nsp={2 * nmo}, got {nsp}"
        sp_sec = extract_tag("Quaternion Kramers Spinor Basis")
        q_blocks = re.findall(r"<MO Quaternion Q0 Q1 Q2 Q3>(.*?)</MO Quaternion Q0 Q1 Q2 Q3>", sp_sec, re.S)
        assert len(q_blocks) == nsp, f"Expected {nsp} spinor blocks, found {len(q_blocks)}"
        U_sp = np.zeros((nsp, nsp), dtype=complex)
        for p, qb in enumerate(q_blocks):
            qmat = np.fromstring(qb, sep=" ").reshape((nmo, 4))
            U_sp[0::2, p] = qmat[:, 0] + 1j * qmat[:, 1]
            U_sp[1::2, p] = qmat[:, 2] + 1j * qmat[:, 3]
        # Verify analytical L2 spinor orthonormality on raw Cartesian primitives!
        S_sp_prim = np.kron(S_ext, np.eye(2))
        ov_sp = U_sp.conj().T @ S_sp_prim @ U_sp
        max_spinor_ovlp_err = float(np.max(np.abs(ov_sp - np.eye(nsp))))
        assert max_spinor_ovlp_err < 1e-12, f"Spinor overlap error {max_spinor_ovlp_err} >= 1e-12"

        krm_pair_err = 0.0
        if krm_mode == "KR":
            for p in range(nmo):
                v = U_sp[:, 2 * p]
                v_tr = np.empty_like(v)
                v_tr[0::2] = -np.conj(v[1::2])
                v_tr[1::2] = np.conj(v[0::2])
                krm_pair_err = max(krm_pair_err, float(np.max(np.abs(U_sp[:, 2 * p + 1] - v_tr))))
            assert krm_pair_err < 1e-12, f"Kramers pairing residual {krm_pair_err} >= 1e-12"

        srdm_sec = extract_tag("Kramers State Specific Spinor 1-RDMs")
        srdm_blocks = re.findall(
            r"<Spinor RDM Block>\s*(\d+)\s+(\S+)\s+(\d+)\s*<Real Part>(.*?)</Real Part>\s*<Imag Part>(.*?)</Imag Part>\s*</Spinor RDM Block>",
            srdm_sec,
            re.S,
        )
        max_srdm_tr_err = 0.0
        max_srdm_herm_err = 0.0
        for st_s, kind, dim_s, r_s, i_s in srdm_blocks:
            dim = int(dim_s)
            mat = np.fromstring(r_s, sep=" ").reshape((dim, dim)) + 1j * np.fromstring(i_s, sep=" ").reshape((dim, dim))
            max_srdm_tr_err = max(max_srdm_tr_err, float(abs(np.trace(mat) - nelec)))
            max_srdm_herm_err = max(max_srdm_herm_err, float(np.max(np.abs(mat - mat.conj().T))))
        assert max_srdm_tr_err < 1e-10, f"Spinor 1-RDM trace error {max_srdm_tr_err} >= 1e-10"
        assert max_srdm_herm_err < 1e-12, f"Spinor 1-RDM Hermiticity error {max_srdm_herm_err} >= 1e-12"

        stdm_sec = extract_tag("Kramers Transition Spinor 1-RDMs")
        stdm_blocks = re.findall(
            r"<Spinor TDM Block>\s*(\d+)\s+(\d+)\s+(\d+)\s*<Real Part>(.*?)</Real Part>\s*<Imag Part>(.*?)</Imag Part>\s*</Spinor TDM Block>",
            stdm_sec,
            re.S,
        )
        spinor_check = {
            "relativistic_hamiltonian": rel_ham,
            "kramers_mode": krm_mode,
            "gas_spec": gas_spec_txt.splitlines(),
            "n_spinor": nsp,
            "max_spinor_overlap_error": max_spinor_ovlp_err,
            "max_kramers_pairing_error": krm_pair_err,
            "max_spinor_rdm_trace_error": max_srdm_tr_err,
            "max_spinor_rdm_herm_error": max_srdm_herm_err,
            "n_spinor_rdm_blocks": len(srdm_blocks),
            "n_spinor_tdm_blocks": len(stdm_blocks),
        }

    assert max_ext_ovlp_err < 1e-11, f"MO overlap error {max_ext_ovlp_err} >= 1e-11"
    assert max_core_ovlp_err < 1e-11, f"Core NO overlap error {max_core_ovlp_err} >= 1e-11"
    assert max_trace_err < 1e-10, f"1-RDM trace error {max_trace_err} >= 1e-10"

    res = {
        "wfx_path": os.path.abspath(wfx_path),
        "n_prim": nprim,
        "n_mo": nmo,
        "n_core_no": len(no_occ),
        "core_no_trace": float(np.sum(no_occ)),
        "max_ext_mo_overlap_error": max_ext_ovlp_err,
        "max_core_no_overlap_error": max_core_ovlp_err,
        "max_rdm_trace_error": max_trace_err,
        "max_diplen_vs_rdm_error": max_dip_mismatch,
        "rdm_traces": rdm_traces,
        "rdm_dipoles_au": rdm_dipoles,
        "tdm_dipoles_au": tdm_dipoles,
        "wetdm_frobenius_norms": wetdm_norms,
        "si_elements": si_elements,
    }
    if spinor_check is not None:
        res["spinor_verification"] = spinor_check
    return res


def _parse_aim_float(tok: str) -> float:
    t = tok.strip().lower()
    if t in ("nan", "+nan", "-nan"):
        return float("nan")
    if t in ("inf", "+inf"):
        return float("inf")
    if t == "-inf":
        return float("-inf")
    return float(tok.replace("D", "E").replace("d", "e"))


def read_aim_results(wfx_path_or_text: Union[str, Path]) -> Dict[str, Any]:
    """Parse augmented <AIM ...> result blocks from an .out.wfx file path or text."""
    if isinstance(wfx_path_or_text, Path):
        text = wfx_path_or_text.read_text(encoding="utf-8")
    elif "<" in wfx_path_or_text and ">" in wfx_path_or_text:
        text = wfx_path_or_text
    else:
        text = Path(wfx_path_or_text).read_text(encoding="utf-8")

    def opt_tag(tag: str) -> Optional[str]:
        m = re.search(rf"<{re.escape(tag)}>(.*?)</{re.escape(tag)}>", text, re.S)
        return m.group(1).strip() if m else None

    out: Dict[str, Any] = {
        "pair_density_unavailable": "<AIM Pair Density Unavailable>" in text,
        "summary": None,
        "critical_points": None,
        "basins": None,
        "iqa": None,
        "approx_density": None,
        "persistence_peaks": None,
        "traced_paths": None,
    }

    s_txt = opt_tag("AIM Results Summary")
    if s_txt is not None:
        summary: Dict[str, Any] = {}
        for ln in s_txt.splitlines():
            parts = ln.split()
            if len(parts) >= 2:
                k, v = parts[0], parts[1]
                if k in ("has_topology", "has_basins", "has_iqa", "is_four_component", "has_approx_density", "has_traced_paths"):
                    summary[k] = bool(int(v))
                elif k == "wall_time_sec":
                    summary[k] = _parse_aim_float(v)
                else:
                    summary[k] = " ".join(parts[1:])
        out["summary"] = summary

    cp_txt = opt_tag("AIM Critical Points")
    if cp_txt is not None:
        lines = [ln.split() for ln in cp_txt.splitlines() if ln.strip()]
        if lines:
            hdr = lines[0]
            ncps = int(hdr[0])
            cps = []
            for row in lines[1 : 1 + ncps]:
                cps.append({
                    "index": int(row[0]),
                    "rank": int(row[1]),
                    "signature": int(row[2]),
                    "type": int(row[3]),
                    "local_test_passed": int(row[4]),
                    "xyz": [_parse_aim_float(x) for x in row[5:8]],
                    "rho": _parse_aim_float(row[8]),
                    "grad_norm": _parse_aim_float(row[9]),
                    "hess_eig": [_parse_aim_float(x) for x in row[10:13]],
                    "laplacian": _parse_aim_float(row[13]),
                    "krawczyk_radius": _parse_aim_float(row[14]),
                })
            out["critical_points"] = {
                "n_cps": ncps,
                "counts_nbrc": [int(x) for x in hdr[1:5]],
                "euler": int(hdr[5]),
                "report_present": int(hdr[6]),
                "status_flags": int(hdr[7]),
                "cps": cps,
            }

    bas_txt = opt_tag("AIM Atomic Basins")
    if bas_txt is not None:
        lines = [ln.split() for ln in bas_txt.splitlines() if ln.strip()]
        if lines:
            hdr = lines[0]
            nat = int(hdr[0])
            atoms = []
            for row in lines[1 : 1 + nat]:
                atoms.append({
                    "atom_index": int(row[0]),
                    "nuclear_charge": _parse_aim_float(row[1]),
                    "center": [_parse_aim_float(x) for x in row[2:5]],
                    "N": _parse_aim_float(row[5]),
                    "q": _parse_aim_float(row[6]),
                    "dipole": [_parse_aim_float(x) for x in row[7:10]],
                    "volume": _parse_aim_float(row[10]),
                    "G": _parse_aim_float(row[11]),
                    "K": _parse_aim_float(row[12]),
                    "L": _parse_aim_float(row[13]),
                    "E_virial": _parse_aim_float(row[14]),
                    "V_IQA": _parse_aim_float(row[15]),
                    "E_IQA": _parse_aim_float(row[16]),
                    "dV_surf": _parse_aim_float(row[17]),
                    "lambda_loc": _parse_aim_float(row[18]),
                    "radial_error_N": _parse_aim_float(row[19]),
                    "radial_error_L": _parse_aim_float(row[20]),
                    "n_points": int(row[21]),
                    "n_unconverged_panels": int(row[22]),
                })
            out["basins"] = {
                "n_atoms": nat,
                "has_iqa": bool(int(hdr[1])),
                "errors_present": bool(int(hdr[2])),
                "atoms": atoms,
            }

    iqa_txt = opt_tag("AIM IQA")
    if iqa_txt is not None:
        first_line = iqa_txt.splitlines()[0].split()
        nat_iqa = int(first_line[0])
        is_4c_iqa = bool(int(first_line[1]))
        iqa_dict: Dict[str, Any] = {"n_atoms": nat_iqa, "is_four_component": is_4c_iqa}
        for subtag, key in (
            ("AIM IQA e_intra", "e_intra"),
            ("AIM IQA e_inter_matrix", "e_inter_matrix"),
            ("AIM IQA v_coul_matrix", "v_coul_matrix"),
            ("AIM IQA v_xc_matrix", "v_xc_matrix"),
            ("AIM IQA v_gaunt_matrix", "v_gaunt_matrix"),
            ("AIM IQA v_breit_retard_matrix", "v_breit_retard_matrix"),
            ("AIM IQA v_nuc_rep_matrix", "v_nuc_rep_matrix"),
            ("AIM IQA 4c Delta AB", "4c_delta_ab"),
        ):
            m = re.search(rf"<{re.escape(subtag)}>(.*?)</{re.escape(subtag)}>", iqa_txt, re.S)
            if m:
                vals = [_parse_aim_float(tok) for tok in m.group(1).split()]
                iqa_dict[key] = vals if key == "e_intra" else np.asarray(vals, dtype=float).reshape(nat_iqa, nat_iqa).tolist()
        out["iqa"] = iqa_dict

    ap_txt = opt_tag("AIM Approximate Density Summary")
    if ap_txt is not None:
        toks = [int(x) for x in ap_txt.split()]
        if len(toks) >= 5:
            out["approx_density"] = {
                "n_centers": toks[0], "lmax": toks[1], "nlm": toks[2],
                "n_angular": toks[3], "n_total_nodes": toks[4],
            }

    pk_txt = opt_tag("AIM Persistence Peaks")
    if pk_txt is not None:
        lines = [ln.split() for ln in pk_txt.splitlines() if ln.strip()]
        if lines:
            hdr = lines[0]
            npk = int(hdr[0])
            out["persistence_peaks"] = {
                "n_peaks": npk,
                "n_superbasin_maxima": int(hdr[1]),
                "n_folded_ripples": int(hdr[2]),
                "n_loop_bonds": int(hdr[3]),
                "n_loop_rings": int(hdr[4]),
                "graph_consistent": bool(int(hdr[5])),
                "persistence_tol": _parse_aim_float(hdr[6]),
                "atom_capture_bohr": _parse_aim_float(hdr[7]),
                "peaks": [
                    {
                        "cp_index": int(r[0]), "parent_peak": int(r[1]),
                        "saddle_cp_index": int(r[2]), "superbasin_maximum_peak": int(r[3]),
                        "nearest_atom": int(r[4]), "is_superbasin_maximum": bool(int(r[5])),
                        "xyz": [_parse_aim_float(x) for x in r[6:9]],
                        "rho": _parse_aim_float(r[9]),
                        "persistence": _parse_aim_float(r[10]),
                    }
                    for r in lines[1 : 1 + npk]
                ],
            }

    tp_txt = opt_tag("AIM Traced Paths")
    if tp_txt is not None:
        hdr = tp_txt.splitlines()[0].split()
        out["traced_paths"] = {
            "n_paths": int(hdr[0]),
            "total_points": int(hdr[1]),
        }

    return out


def main():
    parser = argparse.ArgumentParser(description="OpenMolcas HDF5 to AIM-WFX-3.0 / PGA-WFX-2.0 & AIM HDF5 Exporter")
    parser.add_argument("--scf-h5", help="Path to $Project.scf.h5")
    parser.add_argument("--rassi-h5", help="Path to $Project.rassi.h5")
    parser.add_argument("--krgas-h5", help="Path to $Project.krgas.h5 (2c Quaternion KR/KU-SA-GASSCF)")
    parser.add_argument("--rasscf-h5", help="Path to $Project.rasscf.h5 (standalone or MO_VECTORS/MO_ENERGIES)")
    parser.add_argument("--mclr-h5", help="Optional path to $Project.mclr.h5 for Z-vector relaxed 1-RDMs")
    parser.add_argument("-o", "--output", help="Output .wfx file path")
    parser.add_argument("--aimh5", help="Canonical AIM HDF5 container path (<job>.aim.h5 / .h5)")
    parser.add_argument("--molecule", default=None, help="Optional molecule ID (/molecules/<mol_id>) inside a multi-molecule AIM HDF5 file")
    parser.add_argument("--to-aimh5", dest="to_aimh5", default=None, help="Convert an existing .wfx file directly to --aimh5")
    parser.add_argument("--to-wfx", dest="to_wfx", default=None, help="Export an existing AIM HDF5 file (or --molecule) to -o/--output .wfx")
    parser.add_argument("--efield", nargs=3, type=float, help="Override external electric field Ex Ey Ez (au)")
    parser.add_argument("--bfield", nargs=3, type=float, help="Override external magnetic field Bx By Bz (au)")
    parser.add_argument("--efg", nargs=6, type=float, help="Override external traceless EFG xx xy xz yy yz zz (au)")
    parser.add_argument("--verify-wfx", help="Standalone verification of an existing .wfx file")
    parser.add_argument("--read-aim", help="Parse augmented <AIM ...> result blocks from an .out.wfx file")
    parser.add_argument("--json-out", help="Write verification/export summary JSON")
    args = parser.parse_args()

    result = {}
    if args.to_aimh5:
        if not args.aimh5:
            parser.error("--to-aimh5 requires --aimh5")
        import molcas_aimh5 as mh5_exp
        mh5_exp.write_aimh5_from_wfx(args.to_aimh5, args.aimh5, mol_id=args.molecule)
        result["aimh5"] = mh5_exp.verify_aimh5_against_wfx(args.to_aimh5, args.aimh5, mol_id=args.molecule)
    elif args.to_wfx:
        if not args.output:
            parser.error("--to-wfx requires -o/--output")
        import molcas_aimh5 as mh5_exp
        mh5_exp.export_aimh5_to_wfx(args.to_wfx, args.output, mol_id=args.molecule)
        result["verify"] = verify_wfx_file(args.output)
    elif args.krgas_h5:
        src = args.krgas_h5
        wfx_path = args.output or (re.sub(r"\.h5$", "", src) + ".wfx")
        result["export"] = export_krgas_h5_to_wfx(
            krgas_h5=src,
            out_wfx=wfx_path,
            efield_override=args.efield,
            bfield_override=args.bfield,
            efg_override=args.efg,
        )
        result["verify"] = verify_wfx_file(wfx_path)
        if args.aimh5:
            import molcas_aimh5 as mh5_exp
            ao_ints = mh5_exp.extract_ao_integrals_from_molcas_h5(src)
            mh5_exp.write_aimh5_from_wfx(wfx_path, args.aimh5, mol_id=args.molecule, ao_integrals=ao_ints)
            result["aimh5"] = mh5_exp.verify_aimh5_against_wfx(wfx_path, args.aimh5, mol_id=args.molecule)
    elif args.rassi_h5:
        src = args.rassi_h5
        wfx_path = args.output or (re.sub(r"\.h5$", "", src) + ".wfx")
        result["export"] = export_h5_to_wfx(
            rassi_h5=src,
            out_wfx=wfx_path,
            rasscf_h5=args.rasscf_h5,
            mclr_h5=args.mclr_h5,
            efield_override=args.efield,
            bfield_override=args.bfield,
            efg_override=args.efg,
        )
        result["verify"] = verify_wfx_file(wfx_path)
        if args.aimh5:
            import molcas_aimh5 as mh5_exp
            ao_ints = mh5_exp.extract_ao_integrals_from_molcas_h5(src)
            mh5_exp.write_aimh5_from_wfx(wfx_path, args.aimh5, mol_id=args.molecule, ao_integrals=ao_ints)
            result["aimh5"] = mh5_exp.verify_aimh5_against_wfx(wfx_path, args.aimh5, mol_id=args.molecule)
    elif args.rasscf_h5:
        src = args.rasscf_h5
        wfx_path = args.output or (re.sub(r"\.h5$", "", src) + ".wfx")
        result["export"] = export_rasscf_h5_to_wfx(src, wfx_path)
        result["verify"] = verify_wfx_file(wfx_path)
        if args.aimh5:
            import molcas_aimh5 as mh5_exp
            ao_ints = mh5_exp.extract_ao_integrals_from_molcas_h5(src)
            mh5_exp.write_aimh5_from_wfx(wfx_path, args.aimh5, mol_id=args.molecule, ao_integrals=ao_ints)
            result["aimh5"] = mh5_exp.verify_aimh5_against_wfx(wfx_path, args.aimh5, mol_id=args.molecule)
    elif args.scf_h5:
        src = args.scf_h5
        wfx_path = args.output or (re.sub(r"\.h5$", "", src) + ".wfx")
        result["export"] = export_scf_h5_to_wfx(src, wfx_path)
        if args.aimh5:
            import molcas_aimh5 as mh5_exp
            ao_ints = mh5_exp.extract_ao_integrals_from_molcas_h5(src)
            mh5_exp.write_aimh5_from_wfx(wfx_path, args.aimh5, mol_id=args.molecule, ao_integrals=ao_ints)
            result["aimh5"] = mh5_exp.verify_aimh5_against_wfx(wfx_path, args.aimh5, mol_id=args.molecule)
    elif args.verify_wfx:
        result["verify"] = verify_wfx_file(args.verify_wfx)
    elif args.read_aim:
        result["aim"] = read_aim_results(args.read_aim)
    else:
        parser.error("Provide --rassi-h5, --rasscf-h5, --krgas-h5, --scf-h5, --to-aimh5, --to-wfx, --verify-wfx, or --read-aim")

    if args.json_out:
        os.makedirs(os.path.dirname(os.path.abspath(args.json_out)), exist_ok=True)
        with open(args.json_out, "w", encoding="utf-8") as fj:
            json.dump(result, fj, indent=2)
    print(json.dumps(result.get("aimh5", result.get("verify", result.get("aim", result.get("export")))), indent=2))


if __name__ == "__main__":
    main()
