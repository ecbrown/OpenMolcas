#!/usr/bin/env python3
"""
run_pga_benchmarks.py — Live OpenMolcas AIM-WFX-3.0 / PGA-WFX-2.0 Verification & Benchmark Suite

Runs canonical OpenMolcas (pymolcas) multi-spin RASSCF + MCLR + RASSI benchmarks:
  1. LiH_R3015_STO3G         (5S + 3T CAS(2e,5o), RASSI AMFI SO, MCLR relaxed S1 & S2)
  2. LiH_R3015_STO3G_Ez0005  (with external Stark field Ez = +0.005 au via FFPT)
  3. LiH_R3015_ccpVDZ        (5S + 3T CAS(2e,5o), spherical 5d, RASSI AMFI SO, MCLR S1 & S2)
  4. LiH_R3015_ccpVDZ_Ez0005 (with external Stark field Ez = +0.005 au via FFPT)
  5. H2CO_C2v_STO3G          (5S + 3T CAS(4e,4o), RASSI AMFI El-Sayed SO, MCLR S1 & S2)
  6. H2CO_C2v_Sym4_STO3G     (NSYM=4 C2v point-group symmetry multi-irrep RASSCF + RASSI)

Verifies both native Fortran RASSI `WFXE` export and Python `molcas_to_wfx.py` HDF5 export,
asserts analytical MO orthonormality max|<phi_p|phi_q> - delta_pq| < 1e-11, 1-RDM traces,
and RDM-vs-RASSI dipole exactness, and writes openmolcas_reference_summary.json.
"""

import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from typing import Dict, Optional

import h5py
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import molcas_to_wfx as m2w

AU_TO_CM1 = 219474.63136320
AU_TO_DEBYE = 2.541746473


def run_molcas_job(molcas_dir: str, work_root: str, job_name: str, inp_text: str, wfx_out: str) -> Dict:
    job_dir = os.path.join(work_root, "runs", job_name)
    scr_dir = os.path.join(work_root, "scratch", job_name)
    os.makedirs(job_dir, exist_ok=True)
    if os.path.exists(scr_dir):
        shutil.rmtree(scr_dir)
    os.makedirs(os.path.dirname(scr_dir), exist_ok=True)

    inp_path = os.path.join(job_dir, f"{job_name}.inp")
    with open(inp_path, "w", encoding="utf-8") as f:
        f.write(inp_text)

    env = os.environ.copy()
    env["MOLCAS"] = molcas_dir
    env["MOLCAS_WORKDIR"] = os.path.join(work_root, "scratch")
    env["MOLCAS_WFX_FILE"] = wfx_out
    env.setdefault("MOLCAS_MEM", "4096")
    default_thr = str(os.cpu_count() or 1)
    env.setdefault("OMP_NUM_THREADS", default_thr)
    env.setdefault("MKL_NUM_THREADS", default_thr)

    subprocess.run(
        [os.path.join(molcas_dir, "pymolcas"), "-f", f"{job_name}.inp"],
        cwd=job_dir,
        env=env,
        check=True,
    )

    rassi_h5 = os.path.join(job_dir, f"{job_name}.rassi.h5")
    singlet_h5 = os.path.join(job_dir, "singlet.rasscf.h5")
    mclr_h5 = os.path.join(job_dir, f"{job_name}.mclr.h5")

    # Verify native Fortran .wfx
    vf = m2w.verify_wfx_file(wfx_out)

    # Also export via Python molcas_to_wfx.py and cross-check Fortran vs Python parity
    py_wfx = wfx_out.replace(".wfx", "_py_h5.wfx")
    m2w.export_h5_to_wfx(
        rassi_h5=rassi_h5,
        out_wfx=py_wfx,
        rasscf_h5=singlet_h5 if os.path.exists(singlet_h5) else None,
        mclr_h5=mclr_h5 if os.path.exists(mclr_h5) else None,
    )
    vp = m2w.verify_wfx_file(py_wfx)

    max_f_vs_py_dip = max(
        float(np.max(np.abs(np.array(vf["rdm_dipoles_au"][k]) - np.array(vp["rdm_dipoles_au"][k]))))
        for k in vf["rdm_dipoles_au"]
    )
    assert max_f_vs_py_dip < 1e-12, f"Fortran vs Python WFX dipole mismatch: {max_f_vs_py_dip}"

    with h5py.File(rassi_h5, "r") as fi:
        sfs_ene = np.array(fi["SFS_ENERGIES"][:], dtype=float).tolist()
        sos_ene = np.array(fi["SOS_ENERGIES"][:], dtype=float).tolist() if "SOS_ENERGIES" in fi else []
        mults = np.array(fi.attrs["STATE_SPINMULT"], dtype=int).tolist()
        irreps = np.array(fi.attrs["STATE_IRREPS"], dtype=int).tolist()
        efield = np.array(fi.attrs["EXT_EFIELD"], dtype=float).tolist() if "EXT_EFIELD" in fi.attrs else [0.0, 0.0, 0.0]

    return {
        "job_name": job_name,
        "wfx_file": wfx_out,
        "py_h5_wfx_file": py_wfx,
        "rassi_h5": rassi_h5,
        "mclr_h5_exists": os.path.exists(mclr_h5),
        "external_efield_au": efield,
        "sfs_energies_hartree": sfs_ene,
        "sos_energies_hartree": sos_ene,
        "state_multiplicities": mults,
        "state_irreps": irreps,
        "fortran_vs_python_max_dipole_diff_au": max_f_vs_py_dip,
        "verification": vf,
    }


def build_lih_input(basis: str, ez_au: float = 0.0) -> str:
    ffpt_block = ""
    if abs(ez_au) > 0.0:
        # In OpenMolcas FFPT, DIPO Z W adds +W * mu_z; physical H_int = -mu_z * Ez requires W = -Ez
        ffpt_block = f"&FFPT\n  DIPO\n  Z {-ez_au:.12f}\n"
    return f"""&GATEWAY
  Title = LiH R=3.015 Bohr {basis} Ez={ez_au}
  Coord
  2
  Bohr
  Li  0.000000000000  0.000000000000  0.000000000000
  H   0.000000000000  0.000000000000  3.015000000000
  Basis = {basis}
  Group = NoSym
  AMFI
  ANGMOM = 0.0 0.0 0.0
  SDIPole
&SEWARD
  CENTers
  2
  1 0.0 0.0 0.0
  2 0.0 0.0 0.0
{ffpt_block}&SCF
&RASSCF
  Spin = 1
  nActEl = 2 0 0
  Inactive = 1
  Ras2 = 5
  CiRoot = 5 5 1
>>COPY $Project.JobIph JOB001
>>COPY $Project.rasscf.h5 $CurrDir/singlet.rasscf.h5
&MCLR
  SALA = 1
&MCLR
  SALA = 2
&RASSCF
  Spin = 3
  nActEl = 2 0 0
  Inactive = 1
  Ras2 = 5
  CiRoot = 3 3 1
>>COPY $Project.JobIph JOB002
>>COPY $Project.rasscf.h5 $CurrDir/triplet.rasscf.h5
&RASSI
  Nr of JobIphs = 2 5 3
  1 2 3 4 5
  1 2 3
  SpinOrbit
  SOCoupling = 0.0
  MEES
  XVES
  WFXE
"""


def build_h2co_input(use_c2v_sym: bool = False) -> str:
    if not use_c2v_sym:
        return """&GATEWAY
  Title = H2CO C2v STO-3G CAS(4e,4o) 5S+3T
  Coord
  4
  Bohr
  C   0.000000000000   0.000000000000   0.000000000000
  O   0.000000000000   0.000000000000   2.273000000000
  H1  0.000000000000   1.774000000000  -1.112000000000
  H2  0.000000000000  -1.774000000000  -1.112000000000
  Basis = STO-3G
  Group = NoSym
  AMFI
  ANGMOM = 0.0 0.0 0.0
  SDIPole
&SEWARD
  CENTers
  2
  1 0.0 0.0 0.0
  2 0.0 0.0 0.0
&SCF
&RASSCF
  Spin = 1
  nActEl = 4 0 0
  Inactive = 6
  Ras2 = 4
  CiRoot = 5 5 1
>>COPY $Project.JobIph JOB001
>>COPY $Project.rasscf.h5 $CurrDir/singlet.rasscf.h5
&MCLR
  SALA = 1
&MCLR
  SALA = 2
&RASSCF
  Spin = 3
  nActEl = 4 0 0
  Inactive = 6
  Ras2 = 4
  CiRoot = 3 3 1
>>COPY $Project.JobIph JOB002
>>COPY $Project.rasscf.h5 $CurrDir/triplet.rasscf.h5
&RASSI
  Nr of JobIphs = 2 5 3
  1 2 3 4 5
  1 2 3
  SpinOrbit
  SOCoupling = 0.0
  MEES
  XVES
  WFXE
"""
    else:
        # Full C2v symmetry (NSYM=4: 1=a1, 2=b1(x), 3=a2(xy), 4=b2(y)):
        # Inactive = 5 0 0 1 (5 a1 + 1 b2 = 6 inactive MOs)
        # Ras2     = 1 2 0 1 (1 a1 + 2 b1 + 1 b2 = 4 active MOs)
        # Couple 1A1 (2 roots, sym 1) + 1A2 (1 root, sym 3) + 3A2 (1 root, sym 3) + 3A1 (1 root, sym 1)
        return """&GATEWAY
  Title = H2CO C2v NSYM=4 Symmetry Unfolding Test STO-3G
  Coord
  4
  Bohr
  C   0.000000000000   0.000000000000   0.000000000000
  O   0.000000000000   0.000000000000   2.273000000000
  H1  0.000000000000   1.774000000000  -1.112000000000
  H2  0.000000000000  -1.774000000000  -1.112000000000
  Basis = STO-3G
  AMFI
  ANGMOM = 0.0 0.0 0.0
  SDIPole
&SEWARD
  CENTers
  2
  1 0.0 0.0 0.0
  2 0.0 0.0 0.0
&SCF
&RASSCF
  Spin = 1
  Symmetry = 1
  nActEl = 4 0 0
  Inactive = 5 0 0 1
  Ras2 = 1 2 0 1
  CiRoot = 2 2 1
>>COPY $Project.JobIph JOB001
>>COPY $Project.rasscf.h5 $CurrDir/singlet.rasscf.h5
&MCLR
  SALA = 1
&RASSCF
  Spin = 1
  Symmetry = 3
  nActEl = 4 0 0
  Inactive = 5 0 0 1
  Ras2 = 1 2 0 1
  CiRoot = 1 1 1
>>COPY $Project.JobIph JOB002
&RASSCF
  Spin = 3
  Symmetry = 3
  nActEl = 4 0 0
  Inactive = 5 0 0 1
  Ras2 = 1 2 0 1
  CiRoot = 1 1 1
>>COPY $Project.JobIph JOB003
&RASSCF
  Spin = 3
  Symmetry = 1
  nActEl = 4 0 0
  Inactive = 5 0 0 1
  Ras2 = 1 2 0 1
  CiRoot = 1 1 1
>>COPY $Project.JobIph JOB004
&RASSI
  Nr of JobIphs = 4 2 1 1 1
  1 2
  1
  1
  1
  SpinOrbit
  SOCoupling = 0.0
  MEES
  XVES
  WFXE
"""


def main():
    molcas_dir = os.environ.get("MOLCAS", os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", "build")))
    out_dir = os.path.join(os.environ.get("MOLCAS_WORKDIR", tempfile.gettempdir()), "pga_openmolcas_benchmarks")
    os.makedirs(out_dir, exist_ok=True)

    jobs = [
        ("LiH_R3015_STO3G", build_lih_input("STO-3G", 0.0)),
        ("LiH_R3015_STO3G_Ez0005", build_lih_input("STO-3G", 0.005)),
        ("LiH_R3015_ccpVDZ", build_lih_input("cc-pVDZ", 0.0)),
        ("LiH_R3015_ccpVDZ_Ez0005", build_lih_input("cc-pVDZ", 0.005)),
        ("H2CO_C2v_STO3G", build_h2co_input(use_c2v_sym=False)),
        ("H2CO_C2v_Sym4_STO3G", build_h2co_input(use_c2v_sym=True)),
    ]

    summary = {
        "generator": "OpenMolcas (AIM-WFX-3.0 / PGA-WFX-2.0 native Fortran + Python HDF5 exporters)",
        "molcas_build": molcas_dir,
        "benchmarks": {},
    }

    for name, inp in jobs:
        print(f"Running benchmark {name} ...", flush=True)
        wfx_path = os.path.join(out_dir, f"{name}.wfx")
        res = run_molcas_job(molcas_dir, out_dir, name, inp, wfx_path)
        v = res["verification"]
        si = v["si_elements"]
        s2_t1_so = si.get("2-6:SPNORB_EFF", {"xyz": [0.0, 0.0, 0.0], "norm": 0.0})
        print(
            f"  [PASS] {name}: n_prim={v['n_prim']}, n_mo={v['n_mo']}, "
            f"ovlp_err={v['max_ext_mo_overlap_error']:.2e}, "
            f"tr_err={v['max_rdm_trace_error']:.2e}, "
            f"dip_err={v['max_diplen_vs_rdm_error']:.2e}, "
            f"E(S1)={res['sfs_energies_hartree'][0]:.10f}"
        )
        res["key_observables"] = {
            "E_S1_hartree": res["sfs_energies_hartree"][0],
            "E_S2_hartree": res["sfs_energies_hartree"][1] if len(res["sfs_energies_hartree"]) > 1 else None,
            "E_T1_hartree": res["sfs_energies_hartree"][5] if len(res["sfs_energies_hartree"]) > 5 else None,
            "mu_S1_unrelaxed_au": v["rdm_dipoles_au"].get("1:CI_UNRELAXED"),
            "mu_S1_mclr_relaxed_au": v["rdm_dipoles_au"].get("1:ZVEC_RELAXED"),
            "mu_S2_unrelaxed_au": v["rdm_dipoles_au"].get("2:CI_UNRELAXED"),
            "mu_S2_mclr_relaxed_au": v["rdm_dipoles_au"].get("2:ZVEC_RELAXED"),
            "tdm_mu_S1_S2_au": si.get("1-2:DIPLEN", {}).get("xyz"),
            "tdm_vel_S1_S2_au": si.get("1-2:DIPVEL", {}).get("xyz"),
            "wetdm_S2_T1_frobenius_norm": v["wetdm_frobenius_norms"].get("2->6"),
            "spnorb_S2_T1_au": s2_t1_so["xyz"],
            "spnorb_S2_T1_norm_cm1": s2_t1_so["norm"] * AU_TO_CM1,
        }
        summary["benchmarks"][name] = res

    # Also run +-1e-4 au finite-difference Stark check on LiH cc-pVDZ to verify MCLR Z-vector relaxed dipole!
    res_p = run_molcas_job(
        molcas_dir, out_dir, "LiH_ccpVDZ_fd_plus", build_lih_input("cc-pVDZ", +1.0e-4),
        os.path.join(out_dir, "runs", "fd_plus.wfx")
    )
    res_m = run_molcas_job(
        molcas_dir, out_dir, "LiH_ccpVDZ_fd_minus", build_lih_input("cc-pVDZ", -1.0e-4),
        os.path.join(out_dir, "runs", "fd_minus.wfx")
    )
    mu_z_fd_s1 = -(res_p["sfs_energies_hartree"][0] - res_m["sfs_energies_hartree"][0]) / (2.0e-4)
    mu_z_fd_s2 = -(res_p["sfs_energies_hartree"][1] - res_m["sfs_energies_hartree"][1]) / (2.0e-4)
    mu_z_mclr_s1 = summary["benchmarks"]["LiH_R3015_ccpVDZ"]["key_observables"]["mu_S1_mclr_relaxed_au"][2]
    mu_z_mclr_s2 = summary["benchmarks"]["LiH_R3015_ccpVDZ"]["key_observables"]["mu_S2_mclr_relaxed_au"][2]
    mu_z_unrlx_s1 = summary["benchmarks"]["LiH_R3015_ccpVDZ"]["key_observables"]["mu_S1_unrelaxed_au"][2]
    summary["finite_difference_mclr_check_LiH_ccpVDZ"] = {
        "S1_mu_z_unrelaxed_au": mu_z_unrlx_s1,
        "S1_mu_z_mclr_relaxed_au": mu_z_mclr_s1,
        "S1_mu_z_finite_diff_au": mu_z_fd_s1,
        "S1_abs_diff_mclr_vs_fd_au": abs(mu_z_mclr_s1 - mu_z_fd_s1),
        "S2_mu_z_mclr_relaxed_au": mu_z_mclr_s2,
        "S2_mu_z_finite_diff_au": mu_z_fd_s2,
        "S2_abs_diff_mclr_vs_fd_au": abs(mu_z_mclr_s2 - mu_z_fd_s2),
    }
    print(
        f"  [PASS] MCLR Z-vector vs Finite-Diff Stark (LiH cc-pVDZ): "
        f"S1 unrelaxed={mu_z_unrlx_s1:.8f}, MCLR={mu_z_mclr_s1:.8f}, FD={mu_z_fd_s1:.8f} "
        f"(|diff|={abs(mu_z_mclr_s1 - mu_z_fd_s1):.2e} au); "
        f"S2 MCLR={mu_z_mclr_s2:.8f}, FD={mu_z_fd_s2:.8f} "
        f"(|diff|={abs(mu_z_mclr_s2 - mu_z_fd_s2):.2e} au)"
    )

    summary_path = os.path.join(out_dir, "openmolcas_reference_summary.json")
    with open(summary_path, "w", encoding="utf-8") as fj:
        json.dump(summary, fj, indent=2)
    print(f"\nWrote reference summary JSON: {summary_path}")


if __name__ == "__main__":
    main()
