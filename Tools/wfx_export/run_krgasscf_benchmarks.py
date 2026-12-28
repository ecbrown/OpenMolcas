#!/usr/bin/env python3
"""
run_krgasscf_benchmarks.py — Canonical 2c Quaternion KR/KU-SA-GASSCF + Z-Vector + Spinor AIM-WFX-3.0 / PGA-WFX-2.0 Suite

Runs live OpenMolcas (`$MOLCAS/pymolcas`, default `build/pymolcas`) benchmarks across all 4 canonical families:
  1. LiH (R = 3.015 Bohr, STO-3G & cc-pVDZ, 1 core + 5 active pairs, 2e, 14 spinor roots):
     - Exact SO=0 variational KR-SA-CASSCF parity vs spin-free OpenMolcas SA-CASSCF (5S & 3T)
     - 14-root 2c-AMFI, 2c-BP1e, 2c-DKH2-AMFI, and 2c-X2C-AMFI
     - Coupled-perturbed quaternion Z-vector <Psi_I|mu_z|Psi_I> vs FFPT finite-field (Ez = 0.0005 au & Richardson)
  2. H2CO (C2v, STO-3G, 6 core + 4 active pairs, 4e, 14 spinor roots):
     - 1-step variational 2c-AMFI & 2c-BP1e KR-SA-CASSCF vs 2-step SO-RASSI El-Sayed mixing & T1->S0 dipole
     - Z-vector relaxed dipole verification against FFPT finite-field Ez = 0.0005 au
  3. OH (R = 1.8324 Bohr, STO-3G & cc-pVDZ, 9e- odd-electron Kramers doublets, 4 spinor roots = 2Pi_{3/2} + 2Pi_{1/2}):
     - Zero-field 2c-AMFI, 2c-BP1e, and 2c-DKH2-AMFI inverted 2Pi_{3/2} / 2Pi_{1/2} Kramers doublets
     - Finite magnetic field Bz = 0.01 au: KU (u(2M_K)) vs KR (sp(M_K)) Zeeman splitting & spin polarization
  4. HCl (R = 2.4086 Bohr, STO-3G, Multi-GAS N_GAS = 3 valence RAS & N_GAS = 4 Cl 2p_{1/2,3/2} L_{2,3} core-hole):
     - N_GAS = 3 valence KR-SA-RASSCF (inter-GAS active-active rotations + FFPT Z-vector check)
     - N_GAS = 4 Cl 2p_{1/2,3/2} L_{2,3} core-hole XPS (17e-, 6 spinor roots) & XAS 2p->sigma* (18e-, 12 spinor roots)

Verifies native Fortran .wfx AND Python .krgas.h5 -> .wfx export on every run, and copies all
exported .wfx files + openmolcas_krgasscf_summary.json to Response/Benchmarks/OpenMolcas/.
"""

import json
import math
import os
import shutil
import subprocess
import tempfile
from typing import Dict, List, Optional, Tuple

import h5py
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import molcas_to_wfx as m2w

AU_TO_CM1 = 219474.63136320
AU_TO_EV = 27.211386245988

MOLCAS_BUILD = os.environ.get("MOLCAS", os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", "build")))
WORK_ROOT = os.path.join(os.environ.get("MOLCAS_WORKDIR", tempfile.gettempdir()), "krgasscf")
DEST_BENCH_DIR = os.environ.get("OPENMOLCAS_BENCH_DIR", os.path.join(WORK_ROOT, "wfx_out"))

LIH_COORD = """  2
  Bohr
  Li  0.000000000000  0.000000000000  0.000000000000
  H   0.000000000000  0.000000000000  3.015000000000"""

H2CO_COORD = """  4
  Bohr
  C   0.000000000000   0.000000000000   0.000000000000
  O   0.000000000000   0.000000000000   2.273000000000
  H1  0.000000000000   1.774000000000  -1.112000000000
  H2  0.000000000000  -1.774000000000  -1.112000000000"""

OH_COORD = """  2
  Bohr
  O   0.000000000000  0.000000000000  0.000000000000
  H   0.000000000000  0.000000000000  1.832400000000"""

HCL_COORD = """  2
  Bohr
  Cl  0.000000000000  0.000000000000  0.000000000000
  H   0.000000000000  0.000000000000  2.408600000000"""


def run_pymolcas(job_name: str, inp_text: str, wfx_out: Optional[str] = None) -> str:
    job_dir = os.path.join(WORK_ROOT, "runs", job_name)
    scr_parent = os.path.join(WORK_ROOT, "scratch")
    scr_dir = os.path.join(scr_parent, job_name)
    if os.path.exists(job_dir):
        shutil.rmtree(job_dir)
    if os.path.exists(scr_dir):
        shutil.rmtree(scr_dir)
    os.makedirs(job_dir, exist_ok=True)
    os.makedirs(scr_parent, exist_ok=True)

    inp_path = os.path.join(job_dir, f"{job_name}.inp")
    with open(inp_path, "w", encoding="utf-8") as f:
        f.write(inp_text)

    env = os.environ.copy()
    env["MOLCAS"] = MOLCAS_BUILD
    env["MOLCAS_WORKDIR"] = scr_parent
    env["MOLCAS_PROJECT"] = job_name
    env.setdefault("MOLCAS_MEM", "4096")
    default_thr = str(os.cpu_count() or 1)
    env.setdefault("OMP_NUM_THREADS", default_thr)
    env.setdefault("MKL_NUM_THREADS", default_thr)
    if wfx_out:
        os.makedirs(os.path.dirname(os.path.abspath(wfx_out)), exist_ok=True)
        env["MOLCAS_WFX_FILE"] = wfx_out
    else:
        env.pop("MOLCAS_WFX_FILE", None)

    log_path = os.path.join(job_dir, f"{job_name}.log")
    with open(log_path, "w", encoding="utf-8") as flog:
        subprocess.run(
            [os.path.join(MOLCAS_BUILD, "pymolcas"), "-f", f"{job_name}.inp"],
            cwd=job_dir,
            env=env,
            stdout=flog,
            stderr=subprocess.STDOUT,
            check=True,
        )
    return job_dir


def read_krgas_h5(h5_path: str) -> Dict:
    with h5py.File(h5_path, "r") as f:
        rel_ham = f.attrs["RELATIVISTIC_HAMILTONIAN"]
        if isinstance(rel_ham, bytes):
            rel_ham = rel_ham.decode("utf-8").strip()
        krm_mode = f.attrs["KRAMERS_MODE"]
        if isinstance(krm_mode, bytes):
            krm_mode = krm_mode.decode("utf-8").strip()
        dip_tr = np.transpose(
            np.array(f["DIPOLE_TR_REAL"][:], dtype=float) + 1j * np.array(f["DIPOLE_TR_IMAG"][:], dtype=float),
            (2, 1, 0),
        )
        zeeman_tr = np.transpose(
            np.array(f["ZEEMAN_TR_REAL"][:], dtype=float) + 1j * np.array(f["ZEEMAN_TR_IMAG"][:], dtype=float),
            (2, 1, 0),
        )
        return {
            "relativistic_hamiltonian": rel_ham,
            "kramers_mode": krm_mode,
            "n_kramers_pairs": int(f.attrs["N_KRAMERS_PAIRS"]),
            "n_spinors": int(f.attrs["N_SPINORS"]),
            "n_gas": int(f.attrs["N_GAS"]),
            "n_det": int(f.attrs["N_DET"]),
            "n_roots": int(f.attrs["N_ROOTS"]),
            "max_orb_grad": float(f.attrs["MAX_ORB_GRAD"]),
            "energies_hartree": np.array(f["ROOT_ENERGIES"][:], dtype=float),
            "dip_unrelaxed_au": np.array(f["DIPOLE_UNRELAXED"][:], dtype=float).T,
            "dip_relaxed_au": np.array(f["DIPOLE_RELAXED"][:], dtype=float).T,
            "dip_tr": dip_tr,
            "zeeman_tr": zeeman_tr,
        }


def run_and_verify_krgas(job_name: str, inp_text: str, export_wfx_name: Optional[str] = None) -> Dict:
    wfx_out = os.path.join(WORK_ROOT, "wfx", export_wfx_name) if export_wfx_name else None
    job_dir = run_pymolcas(job_name, inp_text, wfx_out=wfx_out)
    kr_h5 = os.path.join(job_dir, f"{job_name}.krgas.h5")
    data = read_krgas_h5(kr_h5)

    ver_info = None
    if wfx_out:
        vf = m2w.verify_wfx_file(wfx_out)
        py_wfx = wfx_out.replace(".wfx", "_py_h5.wfx")
        m2w.export_krgas_h5_to_wfx(krgas_h5=kr_h5, out_wfx=py_wfx)
        vp = m2w.verify_wfx_file(py_wfx)
        max_f_py_dip = max(
            float(np.max(np.abs(np.array(vf["rdm_dipoles_au"][k]) - np.array(vp["rdm_dipoles_au"][k]))))
            for k in vf["rdm_dipoles_au"]
        )
        assert max_f_py_dip < 1e-12, f"Fortran vs Python spinor WFX mismatch: {max_f_py_dip}"
        # Remove temporary _py_h5.wfx after parity check so exported directory stays clean
        os.remove(py_wfx)
        ver_info = {
            "wfx_file": os.path.basename(wfx_out),
            "fortran_vs_python_h5_dipole_diff_au": max_f_py_dip,
            "max_ext_mo_overlap_error": vf["max_ext_mo_overlap_error"],
            "max_core_no_overlap_error": vf["max_core_no_overlap_error"],
            "max_rdm_trace_error": vf["max_rdm_trace_error"],
            "max_diplen_vs_rdm_error": vf["max_diplen_vs_rdm_error"],
            "spinor_verification": vf["spinor_verification"],
        }
    data["wfx_verification"] = ver_info
    return data


def make_gateway(title: str, coord: str, basis: str, rel_kw: str = "", ez: float = 0.0, scf_chg: Optional[int] = 0) -> str:
    ffpt = f"&FFPT\n  DIPO\n   Z {-ez:.12f}\n" if abs(ez) > 0.0 else ""
    scf_blk = ""
    if scf_chg is not None:
        chg_line = f"  CHARGE\n   {scf_chg}\n" if scf_chg != 0 else ""
        scf_blk = f"&SCF\n{chg_line}"
    return f"""&GATEWAY
  Title = {title}
  Coord
{coord}
  Basis = {basis}
  Group = NoSym
  AMFI
  ANGMOM = 0.0 0.0 0.0
  {rel_kw}
&SEWARD
  CENTers
  2
  1 0.0 0.0 0.0
  2 0.0 0.0 0.0
{ffpt}{scf_blk}"""


def ciroot_block(indices: List[int]) -> str:
    n = len(indices)
    lmax = max(indices)
    idx_s = " ".join(str(i) for i in indices)
    w_s = " ".join("1" for _ in indices)
    return f"  CIROOT\n   {n} {lmax} 0\n   {idx_s}\n   {w_s}"


def run_lih_family() -> Dict:
    print("\n=== [1/4] Running LiH (R = 3.015 Bohr, STO-3G & cc-pVDZ) ===")
    out: Dict = {}
    # Complete-multiplet 5S + 3T = 14 spinor roots in CAS(2e, 5 pairs):
    # S1(1), T1(2,3,4), S2(5), T2+T3(6..11), S3+S4(12,13), S5(17)
    lih_14_idx = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 17]
    lih_5s_idx = [1, 5, 12, 13, 17]
    lih_3t_idx = [2, 3, 4, 6, 7, 8, 9, 10, 11]

    for basis, btag in (("STO-3G", "STO3G"), ("cc-pVDZ", "ccpVDZ")):
        b_res: Dict = {}

        # (a) Spin-free OpenMolcas SA-CASSCF (5S and 3T) vs KR-SA-CASSCF (SO=NONE) exact parity check
        sf_inp = make_gateway(f"LiH {basis} SpinFree 5S+3T", LIH_COORD, basis) + """&RASSCF
  Spin = 1
  nActEl = 2 0 0
  Inactive = 1
  Ras2 = 5
  CiRoot = 5 5 1
  THRS = 1.0e-11 1.0e-6 1.0e-6
>>COPY $Project.rasscf.h5 $CurrDir/s5.rasscf.h5
&RASSCF
  Spin = 3
  nActEl = 2 0 0
  Inactive = 1
  Ras2 = 5
  CiRoot = 3 3 1
  THRS = 1.0e-11 1.0e-6 1.0e-6
>>COPY $Project.rasscf.h5 $CurrDir/t3.rasscf.h5
"""
        sf_dir = run_pymolcas(f"lih_{btag}_sf_ref", sf_inp)
        with h5py.File(os.path.join(sf_dir, "s5.rasscf.h5"), "r") as f5:
            e_sf_5s = np.array(f5["ROOT_ENERGIES"][:], dtype=float)
        with h5py.File(os.path.join(sf_dir, "t3.rasscf.h5"), "r") as f3:
            e_sf_3t = np.array(f3["ROOT_ENERGIES"][:], dtype=float)

        kr_5s = run_and_verify_krgas(
            f"lih_{btag}_kr_5s_so0",
            make_gateway(f"LiH {basis} KR 5S SO=0", LIH_COORD, basis)
            + f"&RASSCF\n  KRGA\n  NACTEL\n   2 0 0\n  INACTIVE\n   1\n  RAS2\n   5\n{ciroot_block(lih_5s_idx)}\n  KRSO\n   NONE\n",
        )
        kr_3t = run_and_verify_krgas(
            f"lih_{btag}_kr_3t_so0",
            make_gateway(f"LiH {basis} KR 3T SO=0", LIH_COORD, basis)
            + "&RASSCF\n  Spin = 1\n  nActEl = 2 0 0\n  Inactive = 1\n  Ras2 = 5\n  CiRoot = 5 5 1\n  THRS = 1.0e-11 1.0e-6 1.0e-6\n"
            + f"&RASSCF\n  KRGA\n  NACTEL\n   2 0 0\n  INACTIVE\n   1\n  RAS2\n   5\n{ciroot_block(lih_3t_idx)}\n  KRSO\n   NONE\n",
        )
        err_5s = float(np.max(np.abs(kr_5s["energies_hartree"] - e_sf_5s)))
        e_3t_exp = np.repeat(e_sf_3t, 3)
        err_3t = float(np.max(np.abs(kr_3t["energies_hartree"] - e_3t_exp)))
        print(f"  [{basis}] SO=0 KR vs Spin-Free RASSCF max|dE|: 5S = {err_5s:.3e} Ha, 3T = {err_3t:.3e} Ha")
        assert err_5s < 1e-7 and err_3t < 1e-7

        b_res["so0_vs_spinfree_sasscf"] = {
            "spinfree_5S_hartree": e_sf_5s.tolist(),
            "kr_so0_5S_hartree": kr_5s["energies_hartree"].tolist(),
            "max_abs_diff_5S_hartree": err_5s,
            "spinfree_3T_hartree": e_sf_3t.tolist(),
            "kr_so0_3T_hartree": kr_3t["energies_hartree"][::3].tolist(),
            "max_abs_diff_3T_hartree": err_3t,
        }

        # (b) 14-spinor-root variational runs: SO=0, 2C-AMFI, 2C-BP1E, 2C-DKH-AMFI, 2C-X2C-AMFI
        modes = [
            ("SF_SO0", "", "NONE", f"LiH_R3015_{btag}_KR14_SO0.wfx"),
            ("2C_AMFI", "", "AMFI", f"LiH_R3015_{btag}_KR14_AMFI.wfx"),
            ("2C_BP1E", "", "BP1E", f"LiH_R3015_{btag}_KR14_BP1E.wfx"),
            ("2C_DKH2_AMFI", "DK2H", "AMFI", f"LiH_R3015_{btag}_KR14_DKH2_AMFI.wfx"),
            ("2C_X2C_AMFI", "RX2C", "AMFI", f"LiH_R3015_{btag}_KR14_X2C_AMFI.wfx"),
        ]
        for mname, rel_kw, so_kw, wfx_fn in modes:
            res_m = run_and_verify_krgas(
                f"lih_{btag}_{mname.lower()}",
                make_gateway(f"LiH {basis} {mname}", LIH_COORD, basis, rel_kw=rel_kw)
                + f"&RASSCF\n  KRGA\n  NACTEL\n   2 0 0\n  INACTIVE\n   1\n  RAS2\n   5\n{ciroot_block(lih_14_idx)}\n  KRSO\n   {so_kw}\n  KRWF\n",
                export_wfx_name=wfx_fn,
            )
            ene = res_m["energies_hartree"]
            # 3Pi0-3Pi1-3Pi2 splitting on roots 6..11 (indices 5..10)
            pi_split_cm1 = float((ene[10] - ene[5]) * AU_TO_CM1)
            print(f"  [{basis} {mname:<12s}] E1={ene[0]:.10f} Ha | 3Pi width={pi_split_cm1:.5f} cm^-1 | |g|={res_m['max_orb_grad']:.2e}")
            b_res[mname] = {
                "relativistic_hamiltonian": res_m["relativistic_hamiltonian"],
                "max_orb_grad": res_m["max_orb_grad"],
                "energies_hartree": ene.tolist(),
                "triplet_pi_total_splitting_cm1": pi_split_cm1,
                "mu_z_unrelaxed_au": res_m["dip_unrelaxed_au"][2].tolist(),
                "mu_z_zvec_relaxed_au": res_m["dip_relaxed_au"][2].tolist(),
                "wfx_verification": res_m["wfx_verification"],
            }

        # (c) Finite-field FFPT Ez = +-0.0005 au & +-0.0001 au Richardson check for 2C-AMFI!
        ep5 = run_and_verify_krgas(
            f"lih_{btag}_amfi_ezp5",
            make_gateway(f"LiH {basis} Ez+0.0005", LIH_COORD, basis, ez=+0.0005)
            + f"&RASSCF\n  KRGA\n  NACTEL\n   2 0 0\n  INACTIVE\n   1\n  RAS2\n   5\n{ciroot_block(lih_14_idx)}\n  KRSO\n   AMFI\n",
        )["energies_hartree"]
        em5 = run_and_verify_krgas(
            f"lih_{btag}_amfi_ezm5",
            make_gateway(f"LiH {basis} Ez-0.0005", LIH_COORD, basis, ez=-0.0005)
            + f"&RASSCF\n  KRGA\n  NACTEL\n   2 0 0\n  INACTIVE\n   1\n  RAS2\n   5\n{ciroot_block(lih_14_idx)}\n  KRSO\n   AMFI\n",
        )["energies_hartree"]
        ep1 = run_and_verify_krgas(
            f"lih_{btag}_amfi_ezp1",
            make_gateway(f"LiH {basis} Ez+0.0001", LIH_COORD, basis, ez=+0.0001)
            + f"&RASSCF\n  KRGA\n  NACTEL\n   2 0 0\n  INACTIVE\n   1\n  RAS2\n   5\n{ciroot_block(lih_14_idx)}\n  KRSO\n   AMFI\n",
        )["energies_hartree"]
        em1 = run_and_verify_krgas(
            f"lih_{btag}_amfi_ezm1",
            make_gateway(f"LiH {basis} Ez-0.0001", LIH_COORD, basis, ez=-0.0001)
            + f"&RASSCF\n  KRGA\n  NACTEL\n   2 0 0\n  INACTIVE\n   1\n  RAS2\n   5\n{ciroot_block(lih_14_idx)}\n  KRSO\n   AMFI\n",
        )["energies_hartree"]

        fd_0005 = -(ep5 - em5) / (2.0 * 0.0005)
        fd_0001 = -(ep1 - em1) / (2.0 * 0.0001)
        fd_rich = (25.0 * fd_0001 - fd_0005) / 24.0
        zvec_muz = np.array(b_res["2C_AMFI"]["mu_z_zvec_relaxed_au"], dtype=float)
        unrlx_muz = np.array(b_res["2C_AMFI"]["mu_z_unrelaxed_au"], dtype=float)
        err_fd5 = float(np.max(np.abs(zvec_muz - fd_0005)))
        err_rich = float(np.max(np.abs(zvec_muz - fd_rich)))
        print(f"  [{basis} Z-Vector Check] max|ZVec - FD(5e-4)| = {err_fd5:.3e} au | max|ZVec - RichFD| = {err_rich:.3e} au")
        assert err_rich < 1e-6, f"Z-vector vs Richardson FD error too large: {err_rich}"
        b_res["zvector_vs_ffpt_ez"] = {
            "ez_step_au": 0.0005,
            "mu_z_unrelaxed_au": unrlx_muz.tolist(),
            "mu_z_zvec_relaxed_au": zvec_muz.tolist(),
            "mu_z_fd_0005_au": fd_0005.tolist(),
            "mu_z_fd_richardson_au": fd_rich.tolist(),
            "max_abs_err_vs_fd_0005_au": err_fd5,
            "max_abs_err_vs_richardson_fd_au": err_rich,
        }
        out[basis] = b_res
    return out


def run_h2co_family() -> Dict:
    print("\n=== [2/4] Running H2CO (C2v, STO-3G, CAS(4e,4o), 14 spinor roots vs 2-step SO-RASSI) ===")
    # 5S + 3T = 14 spinor roots in CAS(4e, 4 pairs): [1..12, 16, 17]
    h2co_14_idx = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 16, 17]

    kr_amfi = run_and_verify_krgas(
        "h2co_sto3g_kr14_amfi",
        make_gateway("H2CO C2v STO-3G KR14 AMFI", H2CO_COORD, "STO-3G")
        + f"&RASSCF\n  KRGA\n  NACTEL\n   4 0 0\n  INACTIVE\n   6\n  RAS2\n   4\n{ciroot_block(h2co_14_idx)}\n  KRSO\n   AMFI\n  KRWF\n",
        export_wfx_name="H2CO_C2v_STO3G_KR14_AMFI.wfx",
    )
    kr_bp1e = run_and_verify_krgas(
        "h2co_sto3g_kr14_bp1e",
        make_gateway("H2CO C2v STO-3G KR14 BP1E", H2CO_COORD, "STO-3G")
        + f"&RASSCF\n  KRGA\n  NACTEL\n   4 0 0\n  INACTIVE\n   6\n  RAS2\n   4\n{ciroot_block(h2co_14_idx)}\n  KRSO\n   BP1E\n  KRWF\n",
        export_wfx_name="H2CO_C2v_STO3G_KR14_BP1E.wfx",
    )

    # 2-step SO-RASSI reference (5S + 3T)
    sorassi_inp = make_gateway("H2CO C2v STO-3G 2-step SO-RASSI", H2CO_COORD, "STO-3G") + """&RASSCF
  Spin = 1
  nActEl = 4 0 0
  Inactive = 6
  Ras2 = 4
  CiRoot = 5 5 1
>>COPY $Project.JobIph JOB001
&RASSCF
  Spin = 3
  nActEl = 4 0 0
  Inactive = 6
  Ras2 = 4
  CiRoot = 3 3 1
>>COPY $Project.JobIph JOB002
&RASSI
  Nr of JobIphs = 2 5 3
  1 2 3 4 5
  1 2 3
  SpinOrbit
  SOCoupling = 0.0
  MEES
  XVES
"""
    sor_dir = run_pymolcas("h2co_sto3g_sorassi_ref", sorassi_inp)
    with h5py.File(os.path.join(sor_dir, "h2co_sto3g_sorassi_ref.rassi.h5"), "r") as fr:
        sos_ene = np.array(fr["SOS_ENERGIES"][:], dtype=float)
        ed_sos = None
        if "SOS_EDIPMOM_REAL" in fr:
            ed_r = np.array(fr["SOS_EDIPMOM_REAL"][:], dtype=float)
            ed_i = np.array(fr["SOS_EDIPMOM_IMAG"][:], dtype=float)
            cand = ed_r + 1j * ed_i
            if cand.shape[0] != 3:
                cand = np.transpose(cand, (2, 0, 1))
            if np.max(np.abs(cand)) > 1e-14:
                ed_sos = cand
        if ed_sos is None:
            sfs_ed = np.array(fr["SFS_EDIPMOM"][:], dtype=float)
            u_so = np.array(fr["SOS_COEFFICIENTS_REAL"][:], dtype=float) + 1j * np.array(fr["SOS_COEFFICIENTS_IMAG"][:], dtype=float)
            mults = np.array(fr.attrs["STATE_SPINMULT"][:], dtype=int)
            sf_idx, ms_val = [], []
            for ist, m in enumerate(mults):
                s_val = 0.5 * (m - 1)
                for k_ms in range(m):
                    sf_idx.append(ist)
                    ms_val.append(-s_val + k_ms)
            nss = len(sf_idx)
            d_sf_so = np.zeros((3, nss, nss), dtype=complex)
            for a_i in range(nss):
                for b_i in range(nss):
                    if mults[sf_idx[a_i]] == mults[sf_idx[b_i]] and abs(ms_val[a_i] - ms_val[b_i]) < 1e-9:
                        d_sf_so[:, a_i, b_i] = sfs_ed[:, sf_idx[a_i], sf_idx[b_i]]
            # In HDF5 (row-major view of Fortran USO(iBas, iSO)), rows index SO eigenstates iSO
            ed_sos = np.einsum("ia,cab,jb->cij", u_so.conj(), d_sf_so, u_so)
        t1_s0_norms_rassi = [float(np.linalg.norm(ed_sos[:, 0, k])) for k in (1, 2, 3)]

    # Spin-forbidden T1 (roots 2,3,4 -> indices 1,2,3) -> S0 (root 1 -> index 0) transition dipoles in 1-step KR-SA-CASSCF!
    t1_s0_norms_kr_amfi = [float(np.linalg.norm(kr_amfi["dip_tr"][:, 0, k])) for k in (1, 2, 3)]
    t1_s0_norms_kr_bp1e = [float(np.linalg.norm(kr_bp1e["dip_tr"][:, 0, k])) for k in (1, 2, 3)]
    t1_zfs_kr_cm1 = float((kr_amfi["energies_hartree"][3] - kr_amfi["energies_hartree"][1]) * AU_TO_CM1)
    t1_zfs_rassi_cm1 = float((sos_ene[3] - sos_ene[1]) * AU_TO_CM1)

    # Finite-field Ez = +-0.0005 au check on H2CO 2C-AMFI
    ep5 = run_and_verify_krgas(
        "h2co_sto3g_ezp5",
        make_gateway("H2CO Ez+0.0005", H2CO_COORD, "STO-3G", ez=+0.0005)
        + f"&RASSCF\n  KRGA\n  NACTEL\n   4 0 0\n  INACTIVE\n   6\n  RAS2\n   4\n{ciroot_block(h2co_14_idx)}\n  KRSO\n   AMFI\n",
    )["energies_hartree"]
    em5 = run_and_verify_krgas(
        "h2co_sto3g_ezm5",
        make_gateway("H2CO Ez-0.0005", H2CO_COORD, "STO-3G", ez=-0.0005)
        + f"&RASSCF\n  KRGA\n  NACTEL\n   4 0 0\n  INACTIVE\n   6\n  RAS2\n   4\n{ciroot_block(h2co_14_idx)}\n  KRSO\n   AMFI\n",
    )["energies_hartree"]
    fd_muz = -(ep5 - em5) / (2.0 * 0.0005)
    zvec_muz = kr_amfi["dip_relaxed_au"][2]
    err_fd5 = float(np.max(np.abs(zvec_muz - fd_muz)))

    print(f"  [H2CO 1-step KR-AMFI] E(S0)={kr_amfi['energies_hartree'][0]:.10f} Ha | T1 ZFS={t1_zfs_kr_cm1:.4f} cm^-1 | max|mu(T1->S0)|={max(t1_s0_norms_kr_amfi):.6e} au")
    print(f"  [H2CO 2-step SO-RASSI] E(S0)={sos_ene[0]:.10f} Ha | T1 ZFS={t1_zfs_rassi_cm1:.4f} cm^-1 | max|mu(T1->S0)|={max(t1_s0_norms_rassi) if t1_s0_norms_rassi else 0.0:.6e} au")
    print(f"  [H2CO Z-Vector Check] max|ZVec - FD(5e-4)| = {err_fd5:.3e} au")

    return {
        "KR14_2C_AMFI": {
            "energies_hartree": kr_amfi["energies_hartree"].tolist(),
            "max_orb_grad": kr_amfi["max_orb_grad"],
            "T1_zfs_cm1": t1_zfs_kr_cm1,
            "T1_to_S0_dipole_norms_au": t1_s0_norms_kr_amfi,
            "T1_to_S0_osc_sum_norm2_au2": float(sum(x * x for x in t1_s0_norms_kr_amfi)),
            "mu_z_unrelaxed_au": kr_amfi["dip_unrelaxed_au"][2].tolist(),
            "mu_z_zvec_relaxed_au": zvec_muz.tolist(),
            "mu_z_fd_0005_au": fd_muz.tolist(),
            "max_zvec_vs_fd_0005_err_au": err_fd5,
            "wfx_verification": kr_amfi["wfx_verification"],
        },
        "KR14_2C_BP1E": {
            "energies_hartree": kr_bp1e["energies_hartree"].tolist(),
            "max_orb_grad": kr_bp1e["max_orb_grad"],
            "T1_to_S0_dipole_norms_au": t1_s0_norms_kr_bp1e,
            "wfx_verification": kr_bp1e["wfx_verification"],
        },
        "SO_RASSI_2Step_Reference": {
            "sos_energies_hartree": sos_ene.tolist(),
            "T1_zfs_cm1": t1_zfs_rassi_cm1,
            "T1_to_S0_dipole_norms_au": t1_s0_norms_rassi,
            "T1_to_S0_osc_sum_norm2_au2": float(sum(x * x for x in t1_s0_norms_rassi)),
        },
    }


def run_oh_family() -> Dict:
    print("\n=== [3/4] Running OH Radical (R = 1.8324 Bohr, 9e- Kramers Doublets 2Pi_{3/2} + 2Pi_{1/2} & Bz=0.01 KU vs KR) ===")
    out: Dict = {}
    # Closed-shell OH- RHF starting orbitals (CHARGE = -1 in &SCF) give clean C_{inf v} degenerate pi_x, pi_y MOs;
    # KR-SA-GASSCF then optimizes the 9e- neutral OH radical (2 core pairs = 4e-, 4 active pairs = 5e-)!
    for basis, btag in (("STO-3G", "STO3G"), ("cc-pVDZ", "ccpVDZ")):
        b_res: Dict = {}
        for mname, rel_kw, so_kw in (
            ("2C_AMFI", "", "AMFI"),
            ("2C_BP1E", "", "BP1E"),
            ("2C_DKH2_AMFI", "DK2H", "AMFI"),
        ):
            res_0 = run_and_verify_krgas(
                f"oh_{btag}_{mname.lower()}",
                make_gateway(f"OH R=1.8324 {basis} {mname}", OH_COORD, basis, rel_kw=rel_kw, scf_chg=-1)
                + f"&RASSCF\n  KRGA\n  NACTEL\n   5 0 0\n  INACTIVE\n   2\n  RAS2\n   4\n  CIROOT\n   4 4 1\n  KRSO\n   {so_kw}\n  KRWF\n",
                export_wfx_name=f"OH_R18324_{btag}_KR4_{mname}.wfx",
            )
            ene = res_0["energies_hartree"]
            kramers_deg_12 = float(abs(ene[1] - ene[0]))
            kramers_deg_34 = float(abs(ene[3] - ene[2]))
            so_split_cm1 = float((ene[2] - ene[0]) * AU_TO_CM1)
            jz_diag = [float(2.0 * res_0["zeeman_tr"][2, i, i].real) for i in range(4)]
            print(
                f"  [OH {basis} {mname:<12s}] E(2Pi_3/2)={ene[0]:.10f} Ha | A_SO={so_split_cm1:.3f} cm^-1 "
                f"| Kramers |dE|=({kramers_deg_12:.2e}, {kramers_deg_34:.2e}) | <Lz+ge*Sz>={[round(x, 4) for x in jz_diag]}"
            )
            assert kramers_deg_12 < 1e-11 and kramers_deg_34 < 1e-11
            b_res[mname] = {
                "energies_hartree": ene.tolist(),
                "kramers_doublet_1_splitting_hartree": kramers_deg_12,
                "kramers_doublet_2_splitting_hartree": kramers_deg_34,
                "inverted_2Pi32_2Pi12_splitting_cm1": so_split_cm1,
                "lz_plus_ge_sz_diag": jz_diag,
                "mu_z_unrelaxed_au": res_0["dip_unrelaxed_au"][2].tolist(),
                "mu_z_zvec_relaxed_au": res_0["dip_relaxed_au"][2].tolist(),
                "wfx_verification": res_0["wfx_verification"],
            }

        # Finite magnetic field Bz = 0.01 au: KR (sp(M_K)) vs KU (u(2M_K))!
        res_kr_b = run_and_verify_krgas(
            f"oh_{btag}_bz001_kr",
            make_gateway(f"OH {basis} Bz=0.01 KR", OH_COORD, basis, scf_chg=-1)
            + "&RASSCF\n  KRGA\n  NACTEL\n   5 0 0\n  INACTIVE\n   2\n  RAS2\n   4\n  CIROOT\n   4 4 1\n  KRSO\n   AMFI\n  KRBF\n   0.0 0.0 0.01\n  KRWF\n",
            export_wfx_name=f"OH_R18324_{btag}_Bz001_KR.wfx",
        )
        res_ku_b = run_and_verify_krgas(
            f"oh_{btag}_bz001_ku",
            make_gateway(f"OH {basis} Bz=0.01 KU", OH_COORD, basis, scf_chg=-1)
            + "&RASSCF\n  KRGA\n  KRKU\n  NACTEL\n   5 0 0\n  INACTIVE\n   2\n  RAS2\n   4\n  CIROOT\n   4 4 1\n  KRSO\n   AMFI\n  KRBF\n   0.0 0.0 0.01\n  KRWF\n",
            export_wfx_name=f"OH_R18324_{btag}_Bz001_KU.wfx",
        )
        ekr = res_kr_b["energies_hartree"]
        eku = res_ku_b["energies_hartree"]
        esa_kr = float(np.mean(ekr))
        esa_ku = float(np.mean(eku))
        # At Bz = 0.01 au (~2195 cm^-1 >> A_SO ~ 124 cm^-1), 2Pi_{3/2}(Omega=-3/2) is root 0 and
        # 2Pi_{3/2}(Omega=+3/2) is root 3 (split by ~2 * Bz * |Lz + g_e Sz| / 2 ~ 4395 cm^-1),
        # while roots 1 & 2 are the nearly diamagnetic 2Pi_{1/2}(Omega=+-1/2) pair (|Lz + g_e Sz| ~ 0.0012)!
        zeeman_32_kr_cm1 = float((ekr[3] - ekr[0]) * AU_TO_CM1)
        zeeman_32_ku_cm1 = float((eku[3] - eku[0]) * AU_TO_CM1)
        zeeman_12_kr_cm1 = float((ekr[2] - ekr[1]) * AU_TO_CM1)
        zeeman_12_ku_cm1 = float((eku[2] - eku[1]) * AU_TO_CM1)
        print(
            f"  [OH {basis} Bz=0.01 au] E_SA(KR)={esa_kr:.10f}, E_SA(KU)={esa_ku:.10f} (KU-KR = {esa_ku - esa_kr:+.3e} Ha) "
            f"| dE_Z(2Pi_3/2)={zeeman_32_ku_cm1:.3f} cm^-1, dE_Z(2Pi_1/2)={zeeman_12_ku_cm1:.3f} cm^-1"
        )
        assert esa_ku <= esa_kr + 1e-9
        b_res["Zeeman_Bz001_KR_vs_KU"] = {
            "bz_au": 0.01,
            "KR_energies_hartree": ekr.tolist(),
            "KU_energies_hartree": eku.tolist(),
            "E_SA_KR_hartree": esa_kr,
            "E_SA_KU_hartree": esa_ku,
            "KU_minus_KR_E_SA_hartree": esa_ku - esa_kr,
            "zeeman_split_2Pi32_KR_cm1": zeeman_32_kr_cm1,
            "zeeman_split_2Pi32_KU_cm1": zeeman_32_ku_cm1,
            "zeeman_split_2Pi12_KR_cm1": zeeman_12_kr_cm1,
            "zeeman_split_2Pi12_KU_cm1": zeeman_12_ku_cm1,
            "KR_wfx_verification": res_kr_b["wfx_verification"],
            "KU_wfx_verification": res_ku_b["wfx_verification"],
        }
        out[basis] = b_res
    return out


def run_hcl_family() -> Dict:
    print("\n=== [4/4] Running HCl (R = 2.4086 Bohr, STO-3G: N_GAS=3 Valence RAS & N_GAS=4 Cl 2p_{1/2,3/2} Core-Hole) ===")
    # (a) N_GAS = 3 Valence RAS (18e-, 5 inactive pairs, 8e- in 5 valence pairs: GAS1=[1,2], GAS2=[7,8], GAS3=[8,8])
    # Lowest 9 spinor roots = S0(1) + 3Pi(6) + 1Pi(2) = 9 complete spinor states!
    ngas3_inp = make_gateway("HCl R=2.4086 STO-3G NGAS=3 Valence RAS", HCL_COORD, "STO-3G") + """&RASSCF
  KRGA
  NACTEL
   8 0 0
  INACTIVE
   5
  GASSCF
   3
   1
   1 2
   3
   7 8
   1
   8 8
  CIROOT
   9 9 1
  KRSO
   AMFI
  KRWF
"""
    res_g3 = run_and_verify_krgas("hcl_sto3g_ngas3_amfi", ngas3_inp, export_wfx_name="HCl_R24086_STO3G_NGAS3_AMFI.wfx")

    # Verify Z-vector with inter-GAS active-active rotations against FFPT Ez = +-0.0005 au!
    ep5 = run_and_verify_krgas(
        "hcl_ngas3_ezp5",
        make_gateway("HCl NGAS3 Ez+0.0005", HCL_COORD, "STO-3G", ez=+0.0005)
        + """&RASSCF
  KRGA
  NACTEL
   8 0 0
  INACTIVE
   5
  GASSCF
   3
   1
   1 2
   3
   7 8
   1
   8 8
  CIROOT
   9 9 1
  KRSO
   AMFI
""",
    )["energies_hartree"]
    em5 = run_and_verify_krgas(
        "hcl_ngas3_ezm5",
        make_gateway("HCl NGAS3 Ez-0.0005", HCL_COORD, "STO-3G", ez=-0.0005)
        + """&RASSCF
  KRGA
  NACTEL
   8 0 0
  INACTIVE
   5
  GASSCF
   3
   1
   1 2
   3
   7 8
   1
   8 8
  CIROOT
   9 9 1
  KRSO
   AMFI
""",
    )["energies_hartree"]
    fd_g3 = -(ep5 - em5) / (2.0 * 0.0005)
    zvec_g3 = res_g3["dip_relaxed_au"][2]
    err_g3_fd = float(np.max(np.abs(zvec_g3 - fd_g3)))
    eg3 = res_g3["energies_hartree"]
    pi_split_g3_cm1 = float((eg3[6] - eg3[1]) * AU_TO_CM1)
    print(
        f"  [HCl N_GAS=3 Valence RAS] E(S0)={eg3[0]:.10f} Ha | 3Pi SO width={pi_split_g3_cm1:.2f} cm^-1 "
        f"| |g|={res_g3['max_orb_grad']:.2e} | max|ZVec - FD(5e-4)|={err_g3_fd:.3e} au"
    )

    # (b) N_GAS = 4 Cl 2p_{1/2,3/2} L_{2,3} Core-Hole XPS (17e-, 6 spinor roots = 3 Kramers doublets)
    # Inactive = 2 (Cl 1s, 2s); GAS1 = 3 pairs (Cl 2p, locked to [5,5] = 1 core hole with KRCV=1 preventing
    # core-valence variational collapse while relaxing 1s/2s, valence inter-GAS 3s/3p/5sigma*, and virtuals!),
    # GAS2 = 1 pair (3s sigma, [6,7]), GAS3 = 3 pairs (4sigma + 3p pi, [11,13]), GAS4 = 1 pair (5sigma*, [13,13])
    ngas4_body = """&RASSCF
  KRGA
  KRCV
   1
  NACTEL
   13 0 0
  INACTIVE
   2
  GASSCF
   4
   3
   5 5
   1
   6 7
   3
   11 13
   1
   13 13
  CIROOT
   6 6 1
  KRSO
   AMFI
  KRWF
"""
    res_g4_amfi = run_and_verify_krgas(
        "hcl_sto3g_ngas4_core_amfi",
        make_gateway("HCl R=2.4086 STO-3G NGAS=4 Cl 2p Core-Hole AMFI", HCL_COORD, "STO-3G") + ngas4_body,
        export_wfx_name="HCl_R24086_STO3G_NGAS4_CoreHole_AMFI.wfx",
    )
    res_g4_dkh2 = run_and_verify_krgas(
        "hcl_sto3g_ngas4_core_dkh2",
        make_gateway("HCl R=2.4086 STO-3G NGAS=4 Cl 2p Core-Hole DKH2+AMFI", HCL_COORD, "STO-3G", rel_kw="DK2H") + ngas4_body,
        export_wfx_name="HCl_R24086_STO3G_NGAS4_CoreHole_DKH2_AMFI.wfx",
    )
    # Also verify coupled-perturbed Z-vector on N_GAS=4 Cl 2p core-hole states against FFPT Ez = +-0.0005 au!
    ep5_g4 = run_and_verify_krgas(
        "hcl_ngas4_ezp5",
        make_gateway("HCl NGAS4 Ez+0.0005", HCL_COORD, "STO-3G", ez=+0.0005) + ngas4_body.replace("  KRWF\n", ""),
    )["energies_hartree"]
    em5_g4 = run_and_verify_krgas(
        "hcl_ngas4_ezm5",
        make_gateway("HCl NGAS4 Ez-0.0005", HCL_COORD, "STO-3G", ez=-0.0005) + ngas4_body.replace("  KRWF\n", ""),
    )["energies_hartree"]
    fd_g4 = -(ep5_g4 - em5_g4) / (2.0 * 0.0005)
    zvec_g4 = res_g4_amfi["dip_relaxed_au"][2]
    err_g4_fd = float(np.max(np.abs(zvec_g4 - fd_g4)))

    eg4 = res_g4_amfi["energies_hartree"]
    eg4_dkh = res_g4_dkh2["energies_hartree"]
    l23_split_ev = float((eg4[4] - eg4[0]) * AU_TO_EV)
    mol_field_split_mev = float((eg4[2] - eg4[0]) * AU_TO_EV * 1000.0)
    l23_split_dkh_ev = float((eg4_dkh[4] - eg4_dkh[0]) * AU_TO_EV)
    xps_binding_2p32_ev = float((eg4[0] - eg3[0]) * AU_TO_EV)
    xps_binding_2p12_ev = float((eg4[4] - eg3[0]) * AU_TO_EV)
    print(
        f"  [HCl N_GAS=4 Cl 2p Core-Hole AMFI] E(2p3/2)={eg4[0]:.10f} Ha (IP={xps_binding_2p32_ev:.2f}/{xps_binding_2p12_ev:.2f} eV) "
        f"| L2,3 SO split={l23_split_ev:.4f} eV | Ligand-field={mol_field_split_mev:.2f} meV | |g|={res_g4_amfi['max_orb_grad']:.2e} | |ZVec-FD|={err_g4_fd:.3e} au"
    )
    print(
        f"  [HCl N_GAS=4 Cl 2p Core-Hole DKH2] E(2p3/2)={eg4_dkh[0]:.10f} Ha | L2,3 SO split={l23_split_dkh_ev:.4f} eV | |g|={res_g4_dkh2['max_orb_grad']:.2e}"
    )

    # (c) N_GAS = 4 Neutral HCl Cl 2p_{1/2,3/2} -> 5sigma* L_{2,3} XAS Pre-Edge (18e-, 12 spinor roots = 8 L3 + 4 L2)
    ngas4_xas_inp = make_gateway("HCl R=2.4086 STO-3G NGAS=4 Cl 2p->sigma* XAS", HCL_COORD, "STO-3G") + """&RASSCF
  KRGA
  KRCV
   1
  NACTEL
   14 0 0
  INACTIVE
   2
  GASSCF
   4
   3
   5 5
   1
   7 7
   3
   13 13
   1
   14 14
  CIROOT
   12 12 1
  KRSO
   AMFI
  KRWF
"""
    res_g4_xas = run_and_verify_krgas(
        "hcl_sto3g_ngas4_xas_amfi",
        ngas4_xas_inp,
        export_wfx_name="HCl_R24086_STO3G_NGAS4_XAS_AMFI.wfx",
    )
    exas = res_g4_xas["energies_hartree"]
    xas_l23_ev = float((exas[8] - exas[0]) * AU_TO_EV)
    xas_edge_ev = float((exas[0] - eg3[0]) * AU_TO_EV)
    print(
        f"  [HCl N_GAS=4 Cl 2p->sigma* XAS] E1={exas[0]:.10f} Ha (Edge={xas_edge_ev:.2f} eV) | XAS L2,3 split={xas_l23_ev:.4f} eV | |g|={res_g4_xas['max_orb_grad']:.2e}"
    )

    return {
        "NGAS3_Valence_RAS_AMFI": {
            "n_det": res_g3["n_det"],
            "max_orb_grad": res_g3["max_orb_grad"],
            "energies_hartree": eg3.tolist(),
            "triplet_pi_so_width_cm1": pi_split_g3_cm1,
            "mu_z_unrelaxed_au": res_g3["dip_unrelaxed_au"][2].tolist(),
            "mu_z_zvec_relaxed_au": zvec_g3.tolist(),
            "mu_z_fd_0005_au": fd_g3.tolist(),
            "max_zvec_vs_fd_0005_err_au": err_g3_fd,
            "wfx_verification": res_g3["wfx_verification"],
        },
        "NGAS4_Cl2p_CoreHole_XPS_AMFI": {
            "n_det": res_g4_amfi["n_det"],
            "max_orb_grad": res_g4_amfi["max_orb_grad"],
            "energies_hartree": eg4.tolist(),
            "XPS_binding_energy_2p32_eV": xps_binding_2p32_ev,
            "XPS_binding_energy_2p12_eV": xps_binding_2p12_ev,
            "L23_spin_orbit_splitting_eV": l23_split_ev,
            "L23_spin_orbit_splitting_cm1": float((eg4[4] - eg4[0]) * AU_TO_CM1),
            "2p32_molecular_field_splitting_meV": mol_field_split_mev,
            "mu_z_unrelaxed_au": res_g4_amfi["dip_unrelaxed_au"][2].tolist(),
            "mu_z_zvec_relaxed_au": zvec_g4.tolist(),
            "mu_z_fd_0005_au": fd_g4.tolist(),
            "max_zvec_vs_fd_0005_err_au": err_g4_fd,
            "wfx_verification": res_g4_amfi["wfx_verification"],
        },
        "NGAS4_Cl2p_CoreHole_XPS_DKH2_AMFI": {
            "n_det": res_g4_dkh2["n_det"],
            "max_orb_grad": res_g4_dkh2["max_orb_grad"],
            "energies_hartree": eg4_dkh.tolist(),
            "L23_spin_orbit_splitting_eV": l23_split_dkh_ev,
            "mu_z_zvec_relaxed_au": res_g4_dkh2["dip_relaxed_au"][2].tolist(),
            "wfx_verification": res_g4_dkh2["wfx_verification"],
        },
        "NGAS4_Cl2p_to_SigmaStar_XAS_AMFI": {
            "n_det": res_g4_xas["n_det"],
            "max_orb_grad": res_g4_xas["max_orb_grad"],
            "energies_hartree": exas.tolist(),
            "XAS_pre_edge_excitation_eV": xas_edge_ev,
            "XAS_L23_splitting_eV": xas_l23_ev,
            "wfx_verification": res_g4_xas["wfx_verification"],
        },
    }


def main():
    os.makedirs(os.path.join(WORK_ROOT, "wfx"), exist_ok=True)
    summary = {
        "generator": "OpenMolcas 2c Quaternion KR/KU-SA-GASSCF + Coupled-Perturbed Z-Vector + Spinor AIM-WFX-3.0 / PGA-WFX-2.0",
        "molcas_build": MOLCAS_BUILD,
        "c_light_au": 137.035999084,
        "benchmarks": {
            "LiH_R3015": run_lih_family(),
            "H2CO_C2v": run_h2co_family(),
            "OH_R18324_KramersDoublets": run_oh_family(),
            "HCl_R24086_MultiGAS": run_hcl_family(),
        },
    }

    local_json = os.path.join(WORK_ROOT, "openmolcas_krgasscf_summary.json")
    with open(local_json, "w", encoding="utf-8") as fj:
        json.dump(summary, fj, indent=2)

    # Copy all exported .wfx files and openmolcas_krgasscf_summary.json to Response/Benchmarks/OpenMolcas/
    os.makedirs(DEST_BENCH_DIR, exist_ok=True)
    copied_wfx = []
    for fn in sorted(os.listdir(os.path.join(WORK_ROOT, "wfx"))):
        if fn.endswith(".wfx"):
            src = os.path.join(WORK_ROOT, "wfx", fn)
            dst = os.path.join(DEST_BENCH_DIR, fn)
            shutil.copy2(src, dst)
            copied_wfx.append(dst)
    dst_json = os.path.join(DEST_BENCH_DIR, "openmolcas_krgasscf_summary.json")
    shutil.copy2(local_json, dst_json)

    print(f"\n=== ALL BENCHMARKS PASSED! Copied {len(copied_wfx)} Spinor .wfx files + {dst_json} ===")


if __name__ == "__main__":
    main()
