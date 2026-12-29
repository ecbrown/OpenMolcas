#!/usr/bin/env python3
"""
molcas_aimh5.py — Canonical 14-Group AIM HDF5 (aimh5 v1.0, libver V110) Exporter & Verifier

Converts OpenMolcas checkpoints (.scf.h5, .rasscf.h5, .rassi.h5, .krgas.h5) and/or
AIM-WFX-3.0 / PGA-WFX-2.0 .wfx files into canonical 14-group AIM HDF5 (.aim.h5 / .h5)
containers matching libaim 0.0.1 1-to-1, supports multi-molecule #mol_id bundles,
round-trips back to .wfx (export_aimh5_to_wfx), and verifies full numerical parity
(verify_aimh5_against_wfx).
"""

import math
import os
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import h5py
import numpy as np

# Keith 1..84 (s..i) -> (lx, ly, lz) table matching libaim CONVENTIONS.md Section 4.2
WFX_LXYZ_84: List[Tuple[int, int, int]] = [
    (0, 0, 0),
    (1, 0, 0), (0, 1, 0), (0, 0, 1),
    (2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1),
    (3, 0, 0), (0, 3, 0), (0, 0, 3), (2, 1, 0), (2, 0, 1), (0, 2, 1), (1, 2, 0), (1, 0, 2), (0, 1, 2), (1, 1, 1),
    (4, 0, 0), (0, 4, 0), (0, 0, 4), (3, 1, 0), (3, 0, 1), (1, 3, 0), (0, 3, 1), (1, 0, 3), (0, 1, 3),
    (2, 2, 0), (2, 0, 2), (0, 2, 2), (2, 1, 1), (1, 2, 1), (1, 1, 2),
    # h (36..56): Keith reverse-lexicographic
    (0, 0, 5), (0, 1, 4), (0, 2, 3), (0, 3, 2), (0, 4, 1), (0, 5, 0),
    (1, 0, 4), (1, 1, 3), (1, 2, 2), (1, 3, 1), (1, 4, 0),
    (2, 0, 3), (2, 1, 2), (2, 2, 1), (2, 3, 0),
    (3, 0, 2), (3, 1, 1), (3, 2, 0),
    (4, 0, 1), (4, 1, 0),
    (5, 0, 0),
    # i (57..84): Keith reverse-lexicographic
    (0, 0, 6), (0, 1, 5), (0, 2, 4), (0, 3, 3), (0, 4, 2), (0, 5, 1), (0, 6, 0),
    (1, 0, 5), (1, 1, 4), (1, 2, 3), (1, 3, 2), (1, 4, 1), (1, 5, 0),
    (2, 0, 4), (2, 1, 3), (2, 2, 2), (2, 3, 1), (2, 4, 0),
    (3, 0, 3), (3, 1, 2), (3, 2, 1), (3, 3, 0),
    (4, 0, 2), (4, 1, 1), (4, 2, 0),
    (5, 0, 1), (5, 1, 0),
    (6, 0, 0),
]
WFX_TYPE_TO_LMN: Dict[int, Tuple[int, int, int]] = {i + 1: t for i, t in enumerate(WFX_LXYZ_84)}
LMN_TO_WFX_TYPE: Dict[Tuple[int, int, int], int] = {t: i + 1 for i, t in enumerate(WFX_LXYZ_84)}

AIMH5_CANONICAL_GROUPS = (
    "geometry",
    "system",
    "basis",
    "orbitals",
    "rdm",
    "fields",
    "multicomponent",
    "integrals",
    "approx_density",
    "aim",
    "metadata",
    "trajectory",
    "response",
    "wfx_passthrough",
)


def split_h5_target(path_spec: Union[str, Path], mol_id: Optional[str] = None) -> Tuple[Path, Optional[str]]:
    """Split optional 'path/to/file.aim.h5#mol_id' specifier."""
    s = os.fspath(path_spec)
    if mol_id is None and "#" in s:
        prefix, tail = s.rsplit("#", 1)
        if tail and prefix.lower().endswith((".h5", ".aimh5", ".aim.h5")):
            return Path(prefix), tail
    return Path(s), mol_id


def _validate_mol_id(mol_id: str) -> None:
    if not mol_id or len(mol_id) > 255 or mol_id in (".", ".."):
        raise ValueError(f"Invalid AIM HDF5 molecule ID: {mol_id!r}")
    for ch in mol_id:
        if ch in ("/", "\\", "#") or ord(ch) < 0x20:
            raise ValueError(f"Invalid AIM HDF5 molecule ID: {mol_id!r}")


def _put_h5_str_scalar(parent: h5py.Group, name: str, val: str) -> h5py.Dataset:
    s = val.strip()
    if not s:
        s = " "
    return parent.create_dataset(name, data=np.bytes_(s))


def _put_h5_str_array(parent: h5py.Group, name: str, vals: Sequence[str], min_len: int = 1) -> h5py.Dataset:
    enc = [v.strip().encode("utf-8") for v in vals]
    width = max(min_len, max((len(b) for b in enc), default=1), 1)
    arr = np.asarray(enc, dtype=f"|S{width}")
    return parent.create_dataset(name, data=arr)


def _replace_str_array_dset(parent: h5py.Group, name: str, vals: Sequence[str], min_len: int = 1) -> h5py.Dataset:
    if name in parent:
        del parent[name]
    return _put_h5_str_array(parent, name, vals, min_len=min_len)


def _decode_h5_str(val: Any) -> str:
    if isinstance(val, (bytes, np.bytes_)):
        return val.decode("utf-8", errors="replace").rstrip("\x00 ")
    return str(val).rstrip("\x00 ")


def _decode_h5_str_array(arr: np.ndarray) -> List[str]:
    return [_decode_h5_str(x) for x in arr.tolist()]


def _extract_top_tags(text: str) -> List[Tuple[str, str]]:
    """Extract top-level <Tag>...</Tag> blocks from WFX text."""
    blocks: List[Tuple[str, str]] = []
    pos = 0
    n = len(text)
    # a slash opens a closing tag, but may stand inside a name: <Virial Ratio (-V/T)>
    tag_re = re.compile(r"<([^<>/\n][^<>\n]*)>")
    while pos < n:
        m = tag_re.search(text, pos)
        if not m:
            break
        tag = m.group(1).strip()
        if tag == "End of WFX File":
            break
        close = f"</{tag}>"
        end_idx = text.find(close, m.end())
        if end_idx < 0:
            pos = m.end()
            continue
        blocks.append((tag, text[m.end():end_idx].strip()))
        pos = end_idx + len(close)
    return blocks


def _parse_wfx_floats(body: str) -> np.ndarray:
    fixed = body.replace("D", "E").replace("d", "e")
    return np.fromstring(fixed, sep=" ", dtype=np.float64)


def _parse_mo_coef_blocks(body: str, n_mo: int, n_prim: int) -> np.ndarray:
    if n_mo == 0:
        return np.zeros((0, n_prim), dtype=np.float64)
    parts = re.split(r"<MO Number>\s*\d+\s*</MO Number>", body)
    chunks = [_parse_wfx_floats(p) for p in parts[1:]]
    if len(chunks) != n_mo:
        raise ValueError(f"Expected {n_mo} MO blocks, found {len(chunks)}")
    return np.stack([c.reshape(n_prim) for c in chunks], axis=0)


def _decode_lxyz_for_prims(lxyz_body: Optional[str], ptypes: np.ndarray, n_prim: int) -> np.ndarray:
    if lxyz_body is not None and n_prim > 0:
        arr = np.fromstring(lxyz_body, sep=" ", dtype=np.int32)
        if arr.size == 3 * n_prim:
            return arr.reshape(n_prim, 3)
    out = np.zeros((n_prim, 3), dtype=np.int32)
    for idx_p, pt in enumerate(ptypes):
        out[idx_p, :] = WFX_TYPE_TO_LMN.get(int(pt), (0, 0, 0))
    return out


def _compute_nuclear_repulsion_energy(charges: np.ndarray, coords: np.ndarray) -> float:
    n = len(charges)
    vnn = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            rij = float(np.linalg.norm(coords[j] - coords[i]))
            if rij > 1e-12:
                vnn += float(charges[i] * charges[j]) / rij
    return vnn


def _fmt_floats_5(arr: np.ndarray) -> str:
    flat = np.asarray(arr, dtype=np.float64).ravel()
    lines = []
    for i in range(0, len(flat), 5):
        lines.append(" ".join(f"{v:22.15E}" for v in flat[i : i + 5]))
    return "\n".join(lines)


def _write_aimh5_molecule_attrs(grp: h5py.Group, title_str: str, source_tag: str, container_kind: str) -> None:
    grp.attrs["format"] = np.bytes_("aimh5")
    grp.attrs["format_name"] = np.bytes_("AIM HDF5")
    grp.attrs["format_version"] = np.bytes_("1.0.0")
    grp.attrs["hdf5_libver"] = np.bytes_("v110")
    grp.attrs["units"] = np.bytes_("hartree_atomic_units")
    grp.attrs["index_base"] = np.int32(0)
    grp.attrs["container_kind"] = np.bytes_(container_kind)
    grp.attrs["producer"] = np.bytes_("OpenMolcas")
    grp.attrs["source_format"] = np.bytes_(source_tag)
    grp.attrs["title"] = np.bytes_(title_str.strip() or "OpenMolcas Wavefunction")


def _open_aimh5_mol_root_ro(hf: h5py.File, mol_id: Optional[str]) -> h5py.Group:
    if mol_id:
        if "molecules" in hf and mol_id in hf["molecules"]:
            return hf["molecules"][mol_id]
        if mol_id == "default" and "geometry" in hf:
            return hf
        raise KeyError(f"Molecule {mol_id!r} not found in {hf.filename}")
    if "geometry" in hf:
        return hf
    if "molecules" in hf:
        mols = hf["molecules"]
        if "project" in hf and "active_molecule" in hf["project"].attrs:
            act = _decode_h5_str(hf["project"].attrs["active_molecule"])
            if act and act in mols:
                return mols[act]
        if "project" in hf and "molecule_ids" in hf["project"]:
            ids = _decode_h5_str_array(hf["project"]["molecule_ids"][:])
            if ids and ids[0] in mols:
                return mols[ids[0]]
        keys = list(mols.keys())
        if keys:
            return mols[keys[0]]
    raise KeyError(f"No molecule groups found in {hf.filename}")


def _unpack_sym_blocks(vec: np.ndarray, nbas: np.ndarray) -> np.ndarray:
    nbast = int(np.sum(nbas))
    out = np.zeros((nbast, nbast), dtype=np.float64)
    off = 0
    voff = 0
    for nb in nbas:
        nb_i = int(nb)
        if nb_i > 0:
            blk = vec[voff : voff + nb_i * nb_i].reshape((nb_i, nb_i), order="F")
            out[off : off + nb_i, off : off + nb_i] = blk
            off += nb_i
            voff += nb_i * nb_i
    return out


def extract_ao_integrals_from_molcas_h5(h5_path: Union[str, Path]) -> Dict[str, Any]:
    """Extract 1e AO overlap/kinetic/nuclear-attraction/Fock/dipole matrices when present in OpenMolcas .h5."""
    out: Dict[str, Any] = {}
    with h5py.File(h5_path, "r") as fi:
        if "POTNUC" in fi.attrs:
            out["core_energy_hartree"] = float(fi.attrs["POTNUC"])
        nsym = int(fi.attrs.get("NSYM", 1))
        if "NBAS" not in fi.attrs:
            return out
        nbas = np.asarray(fi.attrs["NBAS"], dtype=int)
        nbast = int(np.sum(nbas))
        out["n_basis"] = nbast
        if nsym > 1 and "DESYM_MATRIX" in fi:
            sm = np.asarray(fi["DESYM_MATRIX"][:], dtype=np.float64).reshape((nbast, nbast), order="F")
        else:
            sm = np.eye(nbast, dtype=np.float64)

        def to_desym(mat_so: np.ndarray) -> np.ndarray:
            return sm @ mat_so @ sm.T

        if "AO_OVERLAP_MATRIX" in fi:
            s_so = _unpack_sym_blocks(np.asarray(fi["AO_OVERLAP_MATRIX"][:], dtype=np.float64), nbas)
            out["overlap"] = to_desym(s_so)
        if "AO_KINETIC_MATRIX" in fi:
            t_raw = np.asarray(fi["AO_KINETIC_MATRIX"][:], dtype=np.float64)
            t_so = t_raw.reshape((nbast, nbast), order="F") if t_raw.ndim == 1 else t_raw
            out["kinetic"] = to_desym(t_so)
        if "AO_NUCLEAR_ATTRACTION_MATRIX" in fi:
            v_raw = np.asarray(fi["AO_NUCLEAR_ATTRACTION_MATRIX"][:], dtype=np.float64)
            v_so = v_raw.reshape((nbast, nbast), order="F") if v_raw.ndim == 1 else v_raw
            out["nuclear_attraction"] = to_desym(v_so)
        if "AO_FOCKINT_MATRIX" in fi:
            h_so = _unpack_sym_blocks(np.asarray(fi["AO_FOCKINT_MATRIX"][:], dtype=np.float64), nbas)
            out["core_hamiltonian"] = to_desym(h_so)
        if all(f"AO_MLTPL_{c}" in fi for c in ("X", "Y", "Z")):
            dips = [
                to_desym(np.asarray(fi[f"AO_MLTPL_{c}"][:], dtype=np.float64).T)
                for c in ("X", "Y", "Z")
            ]
            out["dipole"] = np.stack(dips, axis=0)
            if "MLTPL_ORIG" in fi:
                orig = np.asarray(fi["MLTPL_ORIG"][:], dtype=np.float64)
                if orig.shape[0] >= 2:
                    out["multipole_origin_bohr"] = orig[1, :3].copy()
        if all(f"AO_MLTPL_{c}" in fi for c in ("XX", "XY", "XZ", "YY", "YZ", "ZZ")):
            quads = [
                to_desym(np.asarray(fi[f"AO_MLTPL_{c}"][:], dtype=np.float64).T)
                for c in ("XX", "XY", "XZ", "YY", "YZ", "ZZ")
            ]
            out["quadrupole"] = np.stack(quads, axis=0)
    return out


def _compute_raw_prim_overlap_and_kinetic(
    coords: np.ndarray, ctr1: np.ndarray, lmn: np.ndarray, exps: np.ndarray
) -> Tuple[np.ndarray, np.ndarray]:
    from molcas_to_wfx import compute_primitive_overlap_and_kinetic

    prim_list = [
        (int(c), LMN_TO_WFX_TYPE.get((int(lx), int(ly), int(lz)), 1), float(a))
        for c, (lx, ly, lz), a in zip(ctr1, lmn, exps)
    ]
    return compute_primitive_overlap_and_kinetic(coords, prim_list)


def write_aimh5_from_wfx(
    wfx_path: Union[str, Path],
    h5_path: Union[str, Path],
    mol_id: Optional[str] = None,
    ao_integrals: Optional[Dict[str, Any]] = None,
    potnuc: Optional[float] = None,
) -> None:
    """Write a canonical 14-group AIM HDF5 (aimh5 v1.0, libver V110) container from a .wfx file."""
    h5_p, parsed_mol_id = split_h5_target(h5_path, mol_id)
    mol_id = parsed_mol_id

    text = Path(wfx_path).read_text(encoding="utf-8")
    top_blocks = _extract_top_tags(text)
    block_map = dict(top_blocks)

    title_str = block_map.get("Title", "OpenMolcas Wavefunction").strip()
    keywords_str = block_map.get("Keywords", "GTO").strip()
    model_str = block_map.get("Model", "Unknown").strip()
    n_nuc = int(block_map["Number of Nuclei"].strip())
    n_prim_l = int(block_map["Number of Primitives"].strip())
    n_occ = (
        int(block_map["Number of Occupied Molecular Orbitals"].strip())
        if "Number of Occupied Molecular Orbitals" in block_map
        else 0
    )
    n_ext_mo = int(block_map["Extended MO Count"].strip()) if "Extended MO Count" in block_map else 0
    n_pert = int(block_map["Number of Perturbations"].strip()) if "Number of Perturbations" in block_map else 0
    net_chg = float(block_map["Net Charge"].strip()) if "Net Charge" in block_map else 0.0
    n_elec = float(block_map["Number of Electrons"].strip())
    n_alpha = int(block_map["Number of Alpha Electrons"].strip()) if "Number of Alpha Electrons" in block_map else 0
    n_beta = int(block_map["Number of Beta Electrons"].strip()) if "Number of Beta Electrons" in block_map else 0
    mult = int(block_map["Electronic Spin Multiplicity"].strip()) if "Electronic Spin Multiplicity" in block_map else 1
    e_tot = float(block_map["Energy = T + Vne + Vee + Vnn"].strip()) if "Energy = T + Vne + Vee + Vnn" in block_map else None
    virial = float(block_map["Virial Ratio (-V/T)"].strip()) if "Virial Ratio (-V/T)" in block_map else None

    nuc_charges = _parse_wfx_floats(block_map["Nuclear Charges"])
    if "Atomic Numbers" in block_map:
        atomic_nums = _parse_wfx_floats(block_map["Atomic Numbers"])
    else:
        atomic_nums = np.rint(nuc_charges).astype(np.float64)
    nuc_coords = _parse_wfx_floats(block_map["Nuclear Cartesian Coordinates"]).reshape(n_nuc, 3)
    if "Nuclear Names" in block_map:
        nuc_names = [ln.strip() for ln in block_map["Nuclear Names"].splitlines() if ln.strip()]
    else:
        nuc_names = [f"A{i + 1}" for i in range(n_nuc)]

    p_ctr_l_1 = np.fromstring(block_map["Primitive Centers"], sep=" ", dtype=np.int32)
    p_type_l = np.fromstring(block_map["Primitive Types"], sep=" ", dtype=np.int32)
    p_exp_l = _parse_wfx_floats(block_map["Primitive Exponents"])
    lmn_l = _decode_lxyz_for_prims(block_map.get("Primitive Exponents Lx Ly Lz"), p_type_l, n_prim_l)

    has_rel = "Relativistic 4c and X2C Spinor Blocks" in block_map
    rel_blocks = _extract_top_tags(block_map["Relativistic 4c and X2C Spinor Blocks"]) if has_rel else []
    rel_map = dict(rel_blocks)

    c_au = float(block_map["Speed of Light au"].strip()) if "Speed of Light au" in block_map else 137.035999084
    ham_str = "NONRELATIVISTIC"
    nuc_model = "POINT"
    kramers_mode = "KR"
    n_prim_s = 0
    if has_rel:
        if "Relativistic Hamiltonian" in rel_map:
            hp = rel_map["Relativistic Hamiltonian"].split()
            ham_str = hp[0]
            if len(hp) > 1:
                c_au = float(hp[1])
        if "Nuclear Charge Distribution" in rel_map:
            nuc_model = rel_map["Nuclear Charge Distribution"].strip()
        if "Kramers Symmetry Mode" in rel_map:
            kramers_mode = rel_map["Kramers Symmetry Mode"].strip()
        if "Small Component Primitive Count" in rel_map:
            n_prim_s = int(rel_map["Small Component Primitive Count"].strip())

    is_spinor = bool(has_rel or "Quaternion Kramers Spinor Basis" in rel_map or "Kramers Spinor Quaternion Coefficients" in rel_map)
    is_4c = bool(n_prim_s > 0)

    vnn_val = float(potnuc) if potnuc is not None else _compute_nuclear_repulsion_energy(nuc_charges, nuc_coords)
    if ao_integrals and "core_energy_hartree" in ao_integrals:
        vnn_val = float(ao_integrals["core_energy_hartree"])

    aim_ver = (block_map.get("AIM Extended WFX Version") or block_map.get("QTAIM Extended WFX Version") or "AIM-WFX-3.0 OPENMOLCAS").strip()
    pga_ver = block_map.get("PGA Extended WFX Version", "").strip()
    source_tag = aim_ver or pga_ver or "AIM-WFX-3.0 OPENMOLCAS"

    h5_p.parent.mkdir(parents=True, exist_ok=True)
    if mol_id is None:
        write_target = h5_p.with_suffix(h5_p.suffix + ".tmp")
        open_mode = "w"
    else:
        _validate_mol_id(mol_id)
        write_target = h5_p
        open_mode = "a" if h5_p.is_file() else "w"

    with h5py.File(write_target, open_mode, libver=("v110", "v110")) as hf:
        if mol_id is None:
            root = hf
            _write_aimh5_molecule_attrs(root, title_str, source_tag, "single_molecule")
        else:
            if "format" not in hf.attrs:
                hf.attrs["format"] = np.bytes_("aimh5")
                hf.attrs["format_name"] = np.bytes_("AIM HDF5")
                hf.attrs["format_version"] = np.bytes_("1.0.0")
                hf.attrs["hdf5_libver"] = np.bytes_("v110")
                hf.attrs["units"] = np.bytes_("hartree_atomic_units")
                hf.attrs["index_base"] = np.int32(0)
                hf.attrs["container_kind"] = np.bytes_("project")
                hf.attrs["producer"] = np.bytes_("OpenMolcas")
                hf.attrs["project_title"] = np.bytes_("OpenMolcas AIM HDF5 Project")
            g_proj = hf.require_group("project")
            g_mols = hf.require_group("molecules")
            if mol_id in g_mols:
                del g_mols[mol_id]
            root = g_mols.create_group(mol_id)
            _write_aimh5_molecule_attrs(root, title_str, source_tag, "single_molecule")

            existing_ids: List[str] = []
            if "molecule_ids" in g_proj:
                existing_ids = [s for s in _decode_h5_str_array(g_proj["molecule_ids"][:]) if s]
            if mol_id not in existing_ids:
                existing_ids.append(mol_id)
            _replace_str_array_dset(g_proj, "molecule_ids", existing_ids, min_len=16)
            g_proj.attrs["title"] = np.bytes_("OpenMolcas AIM HDF5 Project")
            g_proj.attrs["active_molecule"] = np.bytes_(mol_id)
            g_proj.attrs["molecule_count"] = np.int32(len(existing_ids))

        g_geom = root.create_group("geometry")
        g_sys = root.create_group("system")
        g_bas = root.create_group("basis")
        g_orb = root.create_group("orbitals")
        g_rdm = root.create_group("rdm")
        g_fld = root.create_group("fields")
        g_mc = root.create_group("multicomponent")
        g_int = root.create_group("integrals")
        g_approx = root.create_group("approx_density")
        g_aim = root.create_group("aim")
        g_meta = root.create_group("metadata")
        g_traj = root.create_group("trajectory")
        g_resp = root.create_group("response")
        g_pass = root.create_group("wfx_passthrough")

        # 1. /geometry
        g_geom.create_dataset("n_atoms", data=np.int32(n_nuc))
        g_geom.create_dataset("atomic_numbers", data=atomic_nums)
        g_geom.create_dataset("nuclear_charges", data=nuc_charges)
        g_geom.create_dataset("coordinates_bohr", data=nuc_coords)
        _put_h5_str_array(g_geom, "nuclear_names", nuc_names, min_len=8)
        if "AIM Potential Family" in block_map:
            # lines "index kind family potential Z charge", as /geometry/potential_family "kind family potential"
            rows = [" ".join(ln.split()[1:4]) for ln in block_map["AIM Potential Family"].splitlines()
                    if len(ln.split()) >= 4]
            if len(rows) == n_nuc:
                _put_h5_str_array(g_geom, "potential_family", rows, min_len=96)
        _put_h5_str_scalar(g_geom, "nuclear_charge_model", nuc_model)

        # 2. /system
        _put_h5_str_scalar(g_sys, "title", title_str)
        _put_h5_str_scalar(g_sys, "keywords", keywords_str)
        _put_h5_str_scalar(g_sys, "model", model_str)
        g_sys.create_dataset("net_charge", data=np.float64(net_chg))
        g_sys.create_dataset("n_electrons", data=np.float64(n_elec))
        g_sys.create_dataset("n_alpha_electrons", data=np.int32(n_alpha))
        g_sys.create_dataset("n_beta_electrons", data=np.int32(n_beta))
        g_sys.create_dataset("multiplicity", data=np.int32(mult))
        g_sys.create_dataset("n_perturbations", data=np.int32(n_pert))
        if e_tot is not None:
            g_sys.create_dataset("energy_hartree", data=np.float64(e_tot))
        if virial is not None:
            g_sys.create_dataset("virial_ratio", data=np.float64(virial))
        g_sys.create_dataset("is_four_component", data=np.int32(1 if is_4c else 0))
        g_sys.create_dataset("is_spinor", data=np.int32(1 if is_spinor else 0))
        g_sys.create_dataset("is_spin_free", data=np.int32(0 if is_spinor else 1))
        g_sys.create_dataset("c_au", data=np.float64(c_au))
        if has_rel:
            _put_h5_str_scalar(g_sys, "relativistic_hamiltonian", ham_str)
            _put_h5_str_scalar(g_sys, "kramers_symmetry_mode", kramers_mode)
        if aim_ver:
            _put_h5_str_scalar(g_sys, "aim_extended_wfx_version", aim_ver)
        if pga_ver:
            _put_h5_str_scalar(g_sys, "pga_extended_wfx_version", pga_ver)
        pair_unavail = 1 if ("AIM Pair Density Unavailable" in block_map) else 0
        g_sys.create_dataset("pair_density_unavailable", data=np.int32(pair_unavail))
        g_sys.create_dataset("no_exchange", data=np.int32(1 if "AIM No Exchange" in block_map else 0))

        # 3. /basis (0-based center_index, explicit 1D lx/ly/lz)
        bas_sector = "electronic_large" if is_4c else "electronic_scalar"
        g_elu = g_bas.create_group(bas_sector).create_group("unrolled_primitives")
        g_elu.create_dataset("n_primitives", data=np.int32(n_prim_l))
        if n_prim_l > 0:
            g_elu.create_dataset("center_index", data=(p_ctr_l_1 - 1).astype(np.int32))
            g_elu.create_dataset("lx", data=lmn_l[:, 0].astype(np.int32))
            g_elu.create_dataset("ly", data=lmn_l[:, 1].astype(np.int32))
            g_elu.create_dataset("lz", data=lmn_l[:, 2].astype(np.int32))
            g_elu.create_dataset("exponents", data=p_exp_l.astype(np.float64))

        # 4. /orbitals
        g_orb.create_dataset("mo_count", data=np.int32(n_occ))
        if n_occ > 0:
            no_occ = _parse_wfx_floats(block_map["Molecular Orbital Occupation Numbers"])
            no_ene = (
                _parse_wfx_floats(block_map["Molecular Orbital Energies"])
                if "Molecular Orbital Energies" in block_map
                else np.zeros(n_occ, dtype=np.float64)
            )
            sp_types = (
                [ln.strip() for ln in block_map["Molecular Orbital Spin Types"].splitlines() if ln.strip()]
                if "Molecular Orbital Spin Types" in block_map
                else ["Alpha and Beta"] * n_occ
            )
            mo_c = _parse_mo_coef_blocks(block_map["Molecular Orbital Primitive Coefficients"], n_occ, n_prim_l)
            g_orb.create_dataset("occupations", data=no_occ)
            g_orb.create_dataset("energies_hartree", data=no_ene)
            _put_h5_str_array(g_orb, "spin_types", sp_types, min_len=16)
            g_orb.create_dataset("prim_coeffs_re", data=mo_c)

        ext_c: Optional[np.ndarray] = None
        if n_ext_mo > 0 and "Extended MO Primitive Coefficients" in block_map:
            ext_c = _parse_mo_coef_blocks(block_map["Extended MO Primitive Coefficients"], n_ext_mo, n_prim_l)
            g_orb.create_dataset("extended_mo_count", data=np.int32(n_ext_mo))
            g_orb.create_dataset("extended_prim_coeffs_re", data=ext_c)

        if has_rel:
            nsp = int(rel_map["Kramers Spinor Count"].strip()) if "Kramers Spinor Count" in rel_map else 0
            n_kp = int(rel_map["Kramers Pair Spinor Count"].strip()) if "Kramers Pair Spinor Count" in rel_map else (nsp // 2)
            if nsp > 0:
                g_orb.create_dataset("n_spinors", data=np.int32(nsp))
                g_orb.create_dataset("n_kramers_pairs", data=np.int32(n_kp))

            if "Kramers Spinor Quaternion Coefficients" in rel_map and n_kp > 0:
                pairs = re.findall(
                    r"<Kramers Pair>\s*(.*?)\s*</Kramers Pair>",
                    rel_map["Kramers Spinor Quaternion Coefficients"],
                    re.DOTALL,
                )
                gkq = g_orb.create_group("kramers_quaternion")
                p_idx0 = np.zeros(n_kp, dtype=np.int32)
                p_ene = np.zeros(n_kp, dtype=np.float64)
                p_occ = np.zeros(n_kp, dtype=np.float64)
                p_cls = np.zeros(n_kp, dtype=np.int32)
                ql = np.zeros((n_kp, n_prim_l, 4), dtype=np.float64)
                for pi, pblk in enumerate(pairs[:n_kp]):
                    ht = pblk.splitlines()[0].split()
                    p_idx0[pi] = int(ht[0]) - 1
                    p_ene[pi] = float(ht[1])
                    p_occ[pi] = float(ht[2])
                    p_cls[pi] = int(ht[3]) if len(ht) > 3 else 0
                    sub = dict(_extract_top_tags(pblk))
                    ql[pi] = _parse_wfx_floats(sub["Large Quaternion Q0 Q1 Q2 Q3"]).reshape(n_prim_l, 4)
                gkq.create_dataset("pair_index", data=p_idx0)
                gkq.create_dataset("energies_hartree", data=p_ene)
                gkq.create_dataset("occupations", data=p_occ)
                gkq.create_dataset("shell_class", data=p_cls)
                gkq.create_dataset("large_q0123", data=ql)

            if "Quaternion Kramers Spinor Basis" in rel_map and nsp > 0:
                sp_blks = re.findall(
                    r"<Spinor>\s*(.*?)\s*</Spinor>",
                    rel_map["Quaternion Kramers Spinor Basis"],
                    re.DOTALL,
                )
                if sp_blks and ext_c is not None:
                    n_sp_b = len(sp_blks)
                    gsp = g_orb.create_group("spinor_basis")
                    s_pair0 = np.zeros(n_sp_b, dtype=np.int32)
                    s_partner = np.zeros(n_sp_b, dtype=np.int32)
                    s_ene = np.zeros(n_sp_b, dtype=np.float64)
                    s_occ = np.zeros(n_sp_b, dtype=np.float64)
                    s_cls = np.zeros(n_sp_b, dtype=np.int32)
                    s_lbls: List[str] = []
                    mk_dim = ext_c.shape[0]
                    mo_q = np.zeros((n_sp_b, mk_dim, 4), dtype=np.float64)
                    sl_prim = np.zeros((n_sp_b, n_prim_l, 4), dtype=np.float64)
                    for si, sblk in enumerate(sp_blks):
                        slines = [ln for ln in sblk.splitlines() if ln.strip()]
                        ht = slines[0].split()
                        s_pair0[si] = int(ht[1]) - 1
                        s_partner[si] = 1 if (si % 2 == 0) else -1
                        s_lbls.append(ht[3])
                        s_ene[si] = float(ht[4])
                        s_occ[si] = float(ht[5])
                        sub = dict(_extract_top_tags(sblk))
                        qmat = _parse_wfx_floats(sub["MO Quaternion Q0 Q1 Q2 Q3"]).reshape(mk_dim, 4)
                        mo_q[si] = qmat
                        # Project MO quaternion spinor coefficients onto raw Cartesian primitives
                        sl_prim[si] = ext_c.T @ qmat
                    gsp.create_dataset("pair_index", data=s_pair0)
                    gsp.create_dataset("kramers_partner", data=s_partner)
                    gsp.create_dataset("energies_hartree", data=s_ene)
                    gsp.create_dataset("occupations", data=s_occ)
                    gsp.create_dataset("shell_class", data=s_cls)
                    _put_h5_str_array(gsp, "space_labels", s_lbls, min_len=8)
                    gsp.create_dataset("mo_quaternion_q0123", data=mo_q)
                    gsp.create_dataset("large_alpha_beta_re_im", data=sl_prim)

        # 5. /rdm
        if "State Ensemble Metadata" in block_map:
            slines = [ln.strip() for ln in block_map["State Ensemble Metadata"].splitlines() if ln.strip()]
            n_st = int(slines[0])
            gens = g_rdm.create_group("state_ensemble")
            gens.create_dataset("state_count", data=np.int32(n_st))
            s_idx, s_mult, s_irr, s_wt, s_ene, s_lbl = [], [], [], [], [], []
            for ln in slines[1 : 1 + n_st]:
                toks = ln.split(None, 5)
                s_idx.append(int(toks[0]) - 1)
                s_mult.append(int(toks[1]))
                s_irr.append(int(toks[2]))
                s_wt.append(float(toks[3]))
                s_ene.append(float(toks[4]))
                s_lbl.append(toks[5])
            gens.create_dataset("state_index", data=np.asarray(s_idx, dtype=np.int32))
            gens.create_dataset("multiplicity", data=np.asarray(s_mult, dtype=np.int32))
            gens.create_dataset("irrep", data=np.asarray(s_irr, dtype=np.int32))
            gens.create_dataset("weight", data=np.asarray(s_wt, dtype=np.float64))
            gens.create_dataset("energy_hartree", data=np.asarray(s_ene, dtype=np.float64))
            _put_h5_str_array(gens, "label", s_lbl, min_len=64)

        if "State Specific 1-RDMs" in block_map:
            rblocks = re.findall(r"<RDM Block>\s*(.*?)\s*</RDM Block>", block_map["State Specific 1-RDMs"], re.DOTALL)
            if rblocks:
                gss = g_rdm.create_group("state_specific_1rdm")
                dim_1 = n_ext_mo if n_ext_mo > 0 else n_occ
                gss.create_dataset("block_count", data=np.int32(len(rblocks)))
                gss.create_dataset("dimension", data=np.int32(dim_1))
                r_st, r_kind, r_mats = [], [], []
                for blk in rblocks:
                    blines = [ln for ln in blk.splitlines() if ln.strip()]
                    hdr = blines[0].split()
                    r_st.append(int(hdr[0]) - 1)
                    r_kind.append(hdr[1])
                    r_mats.append(_parse_wfx_floats(" ".join(blines[1:])).reshape(dim_1, dim_1))
                gss.create_dataset("state_index", data=np.asarray(r_st, dtype=np.int32))
                _put_h5_str_array(gss, "kind", r_kind, min_len=32)
                gss.create_dataset("matrices", data=np.stack(r_mats, axis=0))

        if "Transition 1-RDMs" in block_map:
            tblocks = re.findall(r"<TDM Block>\s*(.*?)\s*</TDM Block>", block_map["Transition 1-RDMs"], re.DOTALL)
            if tblocks:
                gtd = g_rdm.create_group("transition_1rdm")
                dim_1 = n_ext_mo if n_ext_mo > 0 else n_occ
                gtd.create_dataset("block_count", data=np.int32(len(tblocks)))
                gtd.create_dataset("dimension", data=np.int32(dim_1))
                t_bra, t_ket, t_mult, t_mats = [], [], [], []
                for blk in tblocks:
                    blines = [ln for ln in blk.splitlines() if ln.strip()]
                    hdr = blines[0].split()
                    t_bra.append(int(hdr[0]) - 1)
                    t_ket.append(int(hdr[1]) - 1)
                    t_mult.append(int(hdr[2]))
                    t_mats.append(_parse_wfx_floats(" ".join(blines[1:])).reshape(dim_1, dim_1))
                gtd.create_dataset("bra_state", data=np.asarray(t_bra, dtype=np.int32))
                gtd.create_dataset("ket_state", data=np.asarray(t_ket, dtype=np.int32))
                gtd.create_dataset("multiplicity", data=np.asarray(t_mult, dtype=np.int32))
                gtd.create_dataset("matrices", data=np.stack(t_mats, axis=0))

        if "Spin Transition WE-1-RDMs" in block_map:
            wblocks = re.findall(r"<WETDM Block>\s*(.*?)\s*</WETDM Block>", block_map["Spin Transition WE-1-RDMs"], re.DOTALL)
            if wblocks:
                gwe = g_rdm.create_group("spin_transition_we_1rdm")
                dim_1 = n_ext_mo if n_ext_mo > 0 else n_occ
                gwe.create_dataset("block_count", data=np.int32(len(wblocks)))
                gwe.create_dataset("dimension", data=np.int32(dim_1))
                w_bra, w_ket, w_mb, w_mk, w_mats = [], [], [], [], []
                for blk in wblocks:
                    blines = [ln for ln in blk.splitlines() if ln.strip()]
                    hdr = blines[0].split()
                    w_bra.append(int(hdr[0]) - 1)
                    w_ket.append(int(hdr[1]) - 1)
                    w_mb.append(int(hdr[2]))
                    w_mk.append(int(hdr[3]))
                    w_mats.append(_parse_wfx_floats(" ".join(blines[1:])).reshape(dim_1, dim_1))
                gwe.create_dataset("bra_state", data=np.asarray(w_bra, dtype=np.int32))
                gwe.create_dataset("ket_state", data=np.asarray(w_ket, dtype=np.int32))
                gwe.create_dataset("bra_multiplicity", data=np.asarray(w_mb, dtype=np.int32))
                gwe.create_dataset("ket_multiplicity", data=np.asarray(w_mk, dtype=np.int32))
                gwe.create_dataset("matrices", data=np.stack(w_mats, axis=0))

        if "Active 2-RDMs" in block_map:
            body_a2 = block_map["Active 2-RDMs"]
            b_blocks = re.findall(r"<2RDM Block>\s*(.*?)\s*</2RDM Block>", body_a2, re.DOTALL)
            pre = re.split(r"<2RDM Block>", body_a2, maxsplit=1)[0]
            pre_ints = np.fromstring(pre, sep=" ", dtype=np.int32)
            if pre_ints.size > 0 and int(pre_ints[0]) > 0:
                n_act = int(pre_ints[0])
                act_idx0 = (pre_ints[1 : 1 + n_act] - 1).astype(np.int32)
                ga2 = g_rdm.create_group("active_2rdm")
                ga2.create_dataset("n_active", data=np.int32(n_act))
                ga2.create_dataset("active_mo_indices", data=act_idx0)
                a2_st, a2_tens = [], []
                for blk in b_blocks:
                    blines = [ln for ln in blk.splitlines() if ln.strip()]
                    a2_st.append(int(blines[0].strip()) - 1)
                    a2_tens.append(_parse_wfx_floats(" ".join(blines[1:])))
                ga2.create_dataset("block_count", data=np.int32(len(b_blocks)))
                ga2.create_dataset("state_index", data=np.asarray(a2_st, dtype=np.int32))
                if a2_tens:
                    ga2.create_dataset("tensors", data=np.stack(a2_tens, axis=0))

        if has_rel:
            if "GAS Subspace Specification" in rel_map:
                glines = [ln.strip() for ln in rel_map["GAS Subspace Specification"].splitlines() if ln.strip()]
                hdr = np.asarray([int(x) for x in glines[0].split()], dtype=np.int32)
                tbl = np.asarray([[int(x) for x in ln.split()] for ln in glines[1:]], dtype=np.int32)
                ggas = g_rdm.create_group("gas_subspace")
                ggas.create_dataset("header", data=hdr)
                ggas.create_dataset("table", data=tbl)
            if "Kramers State Specific Spinor 1-RDMs" in rel_map:
                kblks = re.findall(
                    r"<Spinor RDM Block>\s*(.*?)\s*</Spinor RDM Block>",
                    rel_map["Kramers State Specific Spinor 1-RDMs"],
                    re.DOTALL,
                )
                if kblks:
                    gk1 = g_rdm.create_group("kramers_1rdm")
                    gk1.create_dataset("block_count", data=np.int32(len(kblks)))
                    k_st, k_kind, k_dim, k_re, k_im = [], [], [], [], []
                    for blk in kblks:
                        hdr = [ln for ln in blk.splitlines() if ln.strip()][0].split()
                        n_sp_r = int(hdr[2])
                        k_st.append(int(hdr[0]) - 1)
                        k_kind.append(hdr[1])
                        k_dim.append(n_sp_r)
                        sub = dict(_extract_top_tags(blk))
                        k_re.append(_parse_wfx_floats(sub["Real Part"]).reshape(n_sp_r, n_sp_r))
                        k_im.append(_parse_wfx_floats(sub["Imag Part"]).reshape(n_sp_r, n_sp_r))
                    gk1.create_dataset("state_index", data=np.asarray(k_st, dtype=np.int32))
                    _put_h5_str_array(gk1, "kind", k_kind, min_len=64)
                    gk1.create_dataset("dimension", data=np.asarray(k_dim, dtype=np.int32))
                    gk1.create_dataset("re", data=np.stack(k_re, axis=0))
                    gk1.create_dataset("im", data=np.stack(k_im, axis=0))
            if "Kramers Transition Spinor 1-RDMs" in rel_map:
                tblks = re.findall(
                    r"<Spinor TDM Block>\s*(.*?)\s*</Spinor TDM Block>",
                    rel_map["Kramers Transition Spinor 1-RDMs"],
                    re.DOTALL,
                )
                if tblks:
                    gkt = g_rdm.create_group("kramers_transition_1rdm")
                    gkt.create_dataset("block_count", data=np.int32(len(tblks)))
                    t_bra, t_ket, t_re, t_im = [], [], [], []
                    n_sp_t = 0
                    for blk in tblks:
                        hdr = [ln for ln in blk.splitlines() if ln.strip()][0].split()
                        n_sp_t = int(hdr[2])
                        t_bra.append(int(hdr[0]) - 1)
                        t_ket.append(int(hdr[1]) - 1)
                        sub = dict(_extract_top_tags(blk))
                        t_re.append(_parse_wfx_floats(sub["Real Part"]).reshape(n_sp_t, n_sp_t))
                        t_im.append(_parse_wfx_floats(sub["Imag Part"]).reshape(n_sp_t, n_sp_t))
                    gkt.create_dataset("bra_state", data=np.asarray(t_bra, dtype=np.int32))
                    gkt.create_dataset("ket_state", data=np.asarray(t_ket, dtype=np.int32))
                    gkt.create_dataset("dimension", data=np.int32(n_sp_t))
                    gkt.create_dataset("re", data=np.stack(t_re, axis=0))
                    gkt.create_dataset("im", data=np.stack(t_im, axis=0))

        # 6. /fields
        ext_ef = np.zeros(3, dtype=np.float64)
        ext_bf = np.zeros(3, dtype=np.float64)
        ext_efg = np.zeros(6, dtype=np.float64)
        if "External Electromagnetic Fields" in block_map:
            eb = _parse_wfx_floats(block_map["External Electromagnetic Fields"])
            if eb.size >= 12:
                ext_ef = eb[0:3]
                ext_bf = eb[3:6]
                ext_efg = eb[6:12]
            elif eb.size >= 6:
                ext_ef = eb[0:3]
                ext_bf = eb[3:6]
        g_fld.create_dataset("has_ext_field_frame", data=np.int32(0))
        g_fld.create_dataset("ext_efield_au", data=ext_ef)
        g_fld.create_dataset("ext_bfield_au", data=ext_bf)
        g_fld.create_dataset("ext_efg_au", data=ext_efg)
        g_fld.create_dataset("london_giao", data=np.int32(0))

        # 7. /multicomponent
        g_mc.create_dataset("n_species", data=np.int32(0))

        # 8. /integrals
        g_i1e = g_int.create_group("one_electron")
        g_int.create_dataset("eri_notation", data=np.bytes_("chemist_pq_rs"))
        _put_h5_str_scalar(g_int, "provider", "OpenMolcas")
        g_int.create_dataset("core_energy_hartree", data=np.float64(vnn_val))
        if ao_integrals and any(k in ao_integrals for k in ("overlap", "kinetic", "nuclear_attraction", "core_hamiltonian")):
            g_int.create_dataset("has_integrals", data=np.int32(1))
            _put_h5_str_scalar(g_int, "basis_space", "contracted_ao")
            g_int.create_dataset("n_basis", data=np.int32(ao_integrals["n_basis"]))
            for key in ("overlap", "kinetic", "nuclear_attraction", "core_hamiltonian", "dipole", "quadrupole", "multipole_origin_bohr"):
                if key in ao_integrals:
                    g_i1e.create_dataset(key, data=np.asarray(ao_integrals[key], dtype=np.float64))
        elif n_prim_l > 0:
            smat_p, tmat_p = _compute_raw_prim_overlap_and_kinetic(nuc_coords, p_ctr_l_1, lmn_l, p_exp_l)
            g_int.create_dataset("has_integrals", data=np.int32(1))
            _put_h5_str_scalar(g_int, "basis_space", "unrolled_primitives")
            g_int.create_dataset("n_basis", data=np.int32(n_prim_l))
            g_i1e.create_dataset("overlap", data=smat_p)
            g_i1e.create_dataset("kinetic", data=tmat_p)
        else:
            g_int.create_dataset("has_integrals", data=np.int32(0))

        # 9. /approx_density
        g_approx.attrs["present"] = np.int32(0)
        g_approx.create_dataset("present", data=np.int32(0))

        # 10. /aim
        _put_h5_str_scalar(g_aim, "status", "pending")
        g_aim.create_dataset("has_topology", data=np.int32(0))
        g_aim.create_dataset("has_basins", data=np.int32(0))
        g_aim.create_dataset("has_iqa", data=np.int32(0))

        # 11. /metadata
        _put_h5_str_scalar(g_meta, "producer", "OpenMolcas")
        _put_h5_str_scalar(g_meta, "format_version", "1.0.0")
        _put_h5_str_scalar(g_meta, "wfx_source_tag", source_tag)

        # 12. /trajectory
        _ = g_traj

        # 13. /response
        if "Field Sign Convention" in block_map:
            _put_h5_str_scalar(g_resp, "field_sign_convention", block_map["Field Sign Convention"])

        # 14. /wfx_passthrough
        if "State Interaction Matrix Elements" in block_map:
            _put_h5_str_scalar(g_pass, "state_interaction_matrix_elements", block_map["State Interaction Matrix Elements"])
        raw_bytes = text.encode("utf-8")
        if raw_bytes:
            g_pass.create_dataset("raw_wfx_text", data=np.frombuffer(raw_bytes, dtype=np.uint8))

    if mol_id is None:
        os.replace(write_target, h5_p)


def export_aimh5_to_wfx(
    h5_path: Union[str, Path],
    wfx_path: Union[str, Path],
    mol_id: Optional[str] = None,
) -> None:
    """Reconstruct an AIM-WFX-3.0 / PGA-WFX-2.0 .wfx file from an AIM HDF5 (.aim.h5 / .h5) container."""
    h5_p, parsed_mol_id = split_h5_target(h5_path, mol_id)
    mol_id = parsed_mol_id

    lines: List[str] = []
    w = lines.append

    def _emit_ints(tag: str, arr: Sequence[int]) -> None:
        w(f"<{tag}>")
        vals = [int(v) for v in arr]
        for i in range(0, len(vals), 5):
            w(" ".join(f"{v:10d}" for v in vals[i : i + 5]))
        w(f"</{tag}>")

    def _emit_lxyz(tag: str, lx: np.ndarray, ly: np.ndarray, lz: np.ndarray) -> None:
        w(f"<{tag}>")
        for a, b, c in zip(lx, ly, lz):
            w(f" {int(a)} {int(b)} {int(c)}")
        w(f"</{tag}>")

    def _emit_reals(tag: str, arr: np.ndarray) -> None:
        w(f"<{tag}>")
        w(_fmt_floats_5(np.asarray(arr, dtype=np.float64).ravel()))
        w(f"</{tag}>")

    with h5py.File(h5_p, "r") as hf:
        root = _open_aimh5_mol_root_ro(hf, mol_id)
        idx_base = int(root.attrs.get("index_base", 0))
        shift = 1 if idx_base == 0 else 0

        geom = root["geometry"]
        sys_g = root["system"]
        bas = root["basis"]
        orb = root["orbitals"]
        rdm = root["rdm"]
        fld = root["fields"]
        resp = root["response"]
        pas = root["wfx_passthrough"]

        n_atoms = int(geom["n_atoms"][()])
        z_chg = np.asarray(geom["nuclear_charges"][:], dtype=np.float64)
        atnum = np.asarray(geom["atomic_numbers"][:], dtype=np.float64) if "atomic_numbers" in geom else np.rint(z_chg)
        coords = np.asarray(geom["coordinates_bohr"][:], dtype=np.float64).reshape(n_atoms, 3)
        n_names = _decode_h5_str_array(geom["nuclear_names"][:]) if "nuclear_names" in geom else [f"A{i + 1}" for i in range(n_atoms)]

        bas_key = "electronic_scalar/unrolled_primitives" if "electronic_scalar/unrolled_primitives" in bas else "electronic_large/unrolled_primitives"
        elu = bas[bas_key]
        n_prim_l = int(elu["n_primitives"][()])
        ctr_l_1 = np.asarray(elu["center_index"][:], dtype=np.int64) + shift
        lx_l = np.asarray(elu["lx"][:], dtype=np.int64)
        ly_l = np.asarray(elu["ly"][:], dtype=np.int64)
        lz_l = np.asarray(elu["lz"][:], dtype=np.int64)
        exp_l = np.asarray(elu["exponents"][:], dtype=np.float64)
        ptyp_l = np.asarray([LMN_TO_WFX_TYPE.get((int(a), int(b), int(c)), 1) for a, b, c in zip(lx_l, ly_l, lz_l)], dtype=np.int64)

        mo_cnt = int(orb["mo_count"][()]) if "mo_count" in orb else 0
        is_spinor = int(sys_g["is_spinor"][()]) != 0 if "is_spinor" in sys_g else ("kramers_quaternion" in orb)

        w("<Title>")
        w(f" {_decode_h5_str(sys_g['title'][()])}")
        w("</Title>")
        w("<Keywords>")
        w(f" {_decode_h5_str(sys_g['keywords'][()]) if 'keywords' in sys_g else 'GTO'}")
        w("</Keywords>")
        w("<Number of Nuclei>")
        w(f" {n_atoms}")
        w("</Number of Nuclei>")
        w("<Number of Primitives>")
        w(f" {n_prim_l}")
        w("</Number of Primitives>")
        if mo_cnt > 0:
            w("<Number of Occupied Molecular Orbitals>")
            w(f" {mo_cnt}")
            w("</Number of Occupied Molecular Orbitals>")
        if "n_perturbations" in sys_g:
            w("<Number of Perturbations>")
            w(f" {int(sys_g['n_perturbations'][()])}")
            w("</Number of Perturbations>")
        w("<Net Charge>")
        w(f" {float(sys_g['net_charge'][()]):22.15E}")
        w("</Net Charge>")
        w("<Number of Electrons>")
        w(f" {int(round(float(sys_g['n_electrons'][()])))}")
        w("</Number of Electrons>")
        if "n_alpha_electrons" in sys_g:
            w("<Number of Alpha Electrons>")
            w(f" {int(sys_g['n_alpha_electrons'][()])}")
            w("</Number of Alpha Electrons>")
        if "n_beta_electrons" in sys_g:
            w("<Number of Beta Electrons>")
            w(f" {int(sys_g['n_beta_electrons'][()])}")
            w("</Number of Beta Electrons>")
        if "multiplicity" in sys_g:
            w("<Electronic Spin Multiplicity>")
            w(f" {int(sys_g['multiplicity'][()])}")
            w("</Electronic Spin Multiplicity>")
        w("<Model>")
        w(f" {_decode_h5_str(sys_g['model'][()]) if 'model' in sys_g else 'Unknown'}")
        w("</Model>")
        w("<Nuclear Names>")
        for nm in n_names:
            w(f" {nm}")
        w("</Nuclear Names>")
        _emit_ints("Atomic Numbers", [int(round(v)) for v in atnum])
        _emit_reals("Nuclear Charges", z_chg)
        w("<Nuclear Cartesian Coordinates>")
        for row in coords:
            w(f" {row[0]:22.15E} {row[1]:22.15E} {row[2]:22.15E}")
        w("</Nuclear Cartesian Coordinates>")
        _emit_ints("Primitive Centers", ctr_l_1)
        _emit_ints("Primitive Types", ptyp_l)
        _emit_reals("Primitive Exponents", exp_l)

        if mo_cnt > 0:
            _emit_reals("Molecular Orbital Occupation Numbers", orb["occupations"][:])
            if "energies_hartree" in orb:
                _emit_reals("Molecular Orbital Energies", orb["energies_hartree"][:])
            if "spin_types" in orb:
                w("<Molecular Orbital Spin Types>")
                for st in _decode_h5_str_array(orb["spin_types"][:]):
                    w(f" {st}")
                w("</Molecular Orbital Spin Types>")
            c_no = np.asarray(orb["prim_coeffs_re"][:], dtype=np.float64).reshape(mo_cnt, n_prim_l)
            w("<Molecular Orbital Primitive Coefficients>")
            for im in range(mo_cnt):
                w("<MO Number>")
                w(f" {im + 1}")
                w("</MO Number>")
                w(_fmt_floats_5(c_no[im]))
            w("</Molecular Orbital Primitive Coefficients>")

        if "energy_hartree" in sys_g:
            w("<Energy = T + Vne + Vee + Vnn>")
            w(f" {float(sys_g['energy_hartree'][()]):22.15E}")
            w("</Energy = T + Vne + Vee + Vnn>")
        if "virial_ratio" in sys_g:
            w("<Virial Ratio (-V/T)>")
            w(f" {float(sys_g['virial_ratio'][()]):22.15E}")
            w("</Virial Ratio (-V/T)>")

        aim_v = _decode_h5_str(sys_g["aim_extended_wfx_version"][()]) if "aim_extended_wfx_version" in sys_g else "AIM-WFX-3.0 OPENMOLCAS"
        pga_v = _decode_h5_str(sys_g["pga_extended_wfx_version"][()]) if "pga_extended_wfx_version" in sys_g else ""
        if aim_v:
            w("<AIM Extended WFX Version>")
            w(f" {aim_v}")
            w("</AIM Extended WFX Version>")
        if pga_v:
            w("<PGA Extended WFX Version>")
            w(f" {pga_v}")
            w("</PGA Extended WFX Version>")
        _emit_lxyz("Primitive Exponents Lx Ly Lz", lx_l, ly_l, lz_l)

        # the declarations of a potential in the operator travel with the state: no reader may compute an energy
        if "pair_density_unavailable" in sys_g and int(sys_g["pair_density_unavailable"][()]) != 0:
            w("<AIM Pair Density Unavailable>")
            w(" 1")
            w("</AIM Pair Density Unavailable>")
        if "potential_family" in geom:
            w("<AIM Potential Family>")
            for i, row in enumerate(_decode_h5_str_array(geom["potential_family"][:])):
                w(f" {i + 1} {row} {atnum[i]:.4f} {z_chg[i]:.4f}")
            w("</AIM Potential Family>")

        if "field_sign_convention" in resp:
            w("<Field Sign Convention>")
            w(f" {_decode_h5_str(resp['field_sign_convention'][()])}")
            w("</Field Sign Convention>")

        if "extended_mo_count" in orb and "extended_prim_coeffs_re" in orb:
            n_ext = int(orb["extended_mo_count"][()])
            c_ext = np.asarray(orb["extended_prim_coeffs_re"][:], dtype=np.float64).reshape(n_ext, n_prim_l)
            w("<Extended MO Count>")
            w(f" {n_ext}")
            w("</Extended MO Count>")
            w("<Extended MO Primitive Coefficients>")
            for im in range(n_ext):
                w("<MO Number>")
                w(f" {im + 1}")
                w("</MO Number>")
                w(_fmt_floats_5(c_ext[im]))
            w("</Extended MO Primitive Coefficients>")

        if "ext_efield_au" in fld and "ext_bfield_au" in fld:
            ef = np.asarray(fld["ext_efield_au"][:], dtype=np.float64)
            bf = np.asarray(fld["ext_bfield_au"][:], dtype=np.float64)
            efg = np.asarray(fld["ext_efg_au"][:], dtype=np.float64) if "ext_efg_au" in fld else np.zeros(6, dtype=np.float64)
            w("<External Electromagnetic Fields>")
            w(f" {ef[0]:22.15E} {ef[1]:22.15E} {ef[2]:22.15E}")
            w(f" {bf[0]:22.15E} {bf[1]:22.15E} {bf[2]:22.15E}")
            w(" " + " ".join(f"{v:22.15E}" for v in efg))
            w("</External Electromagnetic Fields>")

        if "state_ensemble" in rdm:
            gens = rdm["state_ensemble"]
            n_st = int(gens["state_count"][()])
            w("<State Ensemble Metadata>")
            w(f" {n_st}")
            sidx = np.asarray(gens["state_index"][:], dtype=np.int64) + shift
            smul = np.asarray(gens["multiplicity"][:], dtype=np.int64)
            sirr = np.asarray(gens["irrep"][:], dtype=np.int64)
            swt = np.asarray(gens["weight"][:], dtype=np.float64)
            sene = np.asarray(gens["energy_hartree"][:], dtype=np.float64)
            slbl = _decode_h5_str_array(gens["label"][:])
            for i in range(n_st):
                w(f" {int(sidx[i])} {int(smul[i])} {int(sirr[i])} {swt[i]:22.15E} {sene[i]:22.15E} {slbl[i]}")
            w("</State Ensemble Metadata>")

        if "state_specific_1rdm" in rdm:
            gss = rdm["state_specific_1rdm"]
            sidx = np.asarray(gss["state_index"][:], dtype=np.int64) + shift
            sknd = _decode_h5_str_array(gss["kind"][:])
            mats = np.asarray(gss["matrices"][:], dtype=np.float64)
            w("<State Specific 1-RDMs>")
            for i in range(len(sidx)):
                w("<RDM Block>")
                w(f" {int(sidx[i])}  {sknd[i]}")
                w(_fmt_floats_5(mats[i].ravel()))
                w("</RDM Block>")
            w("</State Specific 1-RDMs>")

        if "transition_1rdm" in rdm:
            gtd = rdm["transition_1rdm"]
            bra = np.asarray(gtd["bra_state"][:], dtype=np.int64) + shift
            ket = np.asarray(gtd["ket_state"][:], dtype=np.int64) + shift
            mul = np.asarray(gtd["multiplicity"][:], dtype=np.int64)
            mats = np.asarray(gtd["matrices"][:], dtype=np.float64)
            w("<Transition 1-RDMs>")
            for i in range(len(bra)):
                w("<TDM Block>")
                w(f" {int(bra[i])}  {int(ket[i])}  {int(mul[i])}")
                w(_fmt_floats_5(mats[i].ravel()))
                w("</TDM Block>")
            w("</Transition 1-RDMs>")

        if "spin_transition_we_1rdm" in rdm:
            gwe = rdm["spin_transition_we_1rdm"]
            bra = np.asarray(gwe["bra_state"][:], dtype=np.int64) + shift
            ket = np.asarray(gwe["ket_state"][:], dtype=np.int64) + shift
            mb = np.asarray(gwe["bra_multiplicity"][:], dtype=np.int64)
            mk_a = np.asarray(gwe["ket_multiplicity"][:], dtype=np.int64)
            mats = np.asarray(gwe["matrices"][:], dtype=np.float64)
            w("<Spin Transition WE-1-RDMs>")
            for i in range(len(bra)):
                w("<WETDM Block>")
                w(f" {int(bra[i])}  {int(ket[i])}  {int(mb[i])}  {int(mk_a[i])}")
                w(_fmt_floats_5(mats[i].ravel()))
                w("</WETDM Block>")
            w("</Spin Transition WE-1-RDMs>")

        if "active_2rdm" in rdm:
            ga2 = rdm["active_2rdm"]
            n_act = int(ga2["n_active"][()])
            amap = np.asarray(ga2["active_mo_indices"][:], dtype=np.int64) + shift
            sidx = np.asarray(ga2["state_index"][:], dtype=np.int64) + shift
            tens = np.asarray(ga2["tensors"][:], dtype=np.float64)
            w("<Active 2-RDMs>")
            w(f" {n_act}")
            w(" " + " ".join(f"{int(v):8d}" for v in amap))
            for i in range(len(sidx)):
                w("<2RDM Block>")
                w(f" {int(sidx[i])}")
                w(_fmt_floats_5(tens[i].ravel()))
                w("</2RDM Block>")
            w("</Active 2-RDMs>")

        if "state_interaction_matrix_elements" in pas:
            w("<State Interaction Matrix Elements>")
            w(_decode_h5_str(pas["state_interaction_matrix_elements"][()]))
            w("</State Interaction Matrix Elements>")

        if is_spinor:
            w("<Relativistic 4c and X2C Spinor Blocks>")
            ham = _decode_h5_str(sys_g["relativistic_hamiltonian"][()]) if "relativistic_hamiltonian" in sys_g else "2C-AMFI"
            c_au = float(sys_g["c_au"][()]) if "c_au" in sys_g else 137.035999084
            w("<Relativistic Hamiltonian>")
            w(f" {ham} {c_au:22.15E}")
            w("</Relativistic Hamiltonian>")
            w("<Kramers Symmetry Mode>")
            w(f" {_decode_h5_str(sys_g['kramers_symmetry_mode'][()]) if 'kramers_symmetry_mode' in sys_g else 'KR'}")
            w("</Kramers Symmetry Mode>")
            if "gas_subspace" in rdm:
                ggas = rdm["gas_subspace"]
                hdr = np.asarray(ggas["header"][:], dtype=np.int64)
                tbl = np.asarray(ggas["table"][:], dtype=np.int64)
                w("<GAS Subspace Specification>")
                w(" " + " ".join(f"{int(x):6d}" for x in hdr))
                for row in tbl:
                    w(" " + " ".join(f"{int(x):6d}" for x in row))
                w("</GAS Subspace Specification>")
            w("<Small Component Primitive Count>")
            w(" 0")
            w("</Small Component Primitive Count>")
            n_sp = int(orb["n_spinors"][()]) if "n_spinors" in orb else 0
            n_kp = int(orb["n_kramers_pairs"][()]) if "n_kramers_pairs" in orb else (n_sp // 2)
            w("<Kramers Spinor Count>")
            w(f" {n_sp}")
            w("</Kramers Spinor Count>")
            if "spinor_basis" in orb and "mo_quaternion_q0123" in orb["spinor_basis"]:
                gsp = orb["spinor_basis"]
                s_pi = np.asarray(gsp["pair_index"][:], dtype=np.int64) + shift
                s_en = np.asarray(gsp["energies_hartree"][:], dtype=np.float64)
                s_oc = np.asarray(gsp["occupations"][:], dtype=np.float64)
                s_lb = _decode_h5_str_array(gsp["space_labels"][:])
                mo_q = np.asarray(gsp["mo_quaternion_q0123"][:], dtype=np.float64)
                w("<Quaternion Kramers Spinor Basis>")
                for s in range(n_sp):
                    partner_idx = (s + 2) if (s % 2 == 0) else s
                    w("<Spinor>")
                    w(f" {s + 1:4d}  {int(s_pi[s]):4d}  {partner_idx:4d}  {s_lb[s]:<8s}  {s_en[s]:22.15E}  {s_oc[s]:22.15E}")
                    w("<MO Quaternion Q0 Q1 Q2 Q3>")
                    for row in mo_q[s]:
                        w(f" {row[0]:22.15E} {row[1]:22.15E} {row[2]:22.15E} {row[3]:22.15E}")
                    w("</MO Quaternion Q0 Q1 Q2 Q3>")
                    w("</Spinor>")
                w("</Quaternion Kramers Spinor Basis>")
            if "kramers_quaternion" in orb:
                gkq = orb["kramers_quaternion"]
                p_idx = np.asarray(gkq["pair_index"][:], dtype=np.int64) + shift
                p_ene = np.asarray(gkq["energies_hartree"][:], dtype=np.float64)
                p_occ = np.asarray(gkq["occupations"][:], dtype=np.float64)
                p_cls = np.asarray(gkq["shell_class"][:], dtype=np.int64) if "shell_class" in gkq else np.zeros(n_kp, dtype=np.int64)
                ql = np.asarray(gkq["large_q0123"][:], dtype=np.float64).reshape(n_kp, n_prim_l, 4)
                w("<Kramers Pair Spinor Count>")
                w(f" {n_kp}")
                w("</Kramers Pair Spinor Count>")
                w("<Kramers Spinor Quaternion Coefficients>")
                for p in range(n_kp):
                    w("<Kramers Pair>")
                    w(f" {int(p_idx[p]):4d}  {p_ene[p]:22.15E}  {p_occ[p]:22.15E}  {int(p_cls[p]):4d}")
                    w("<Large Quaternion Q0 Q1 Q2 Q3>")
                    for row in ql[p]:
                        w(f" {row[0]:22.15E} {row[1]:22.15E} {row[2]:22.15E} {row[3]:22.15E}")
                    w("</Large Quaternion Q0 Q1 Q2 Q3>")
                    w("</Kramers Pair>")
                w("</Kramers Spinor Quaternion Coefficients>")
            if "kramers_1rdm" in rdm:
                gk1 = rdm["kramers_1rdm"]
                kst = np.asarray(gk1["state_index"][:], dtype=np.int64) + shift
                kkd = _decode_h5_str_array(gk1["kind"][:])
                kdm = np.asarray(gk1["dimension"][:], dtype=np.int64)
                kre = np.asarray(gk1["re"][:], dtype=np.float64)
                kim = np.asarray(gk1["im"][:], dtype=np.float64)
                w("<Kramers State Specific Spinor 1-RDMs>")
                for b in range(len(kst)):
                    d = int(kdm[b])
                    w("<Spinor RDM Block>")
                    w(f" {int(kst[b])}  {kkd[b]}  {d}")
                    _emit_reals("Real Part", kre[b].reshape(d, d))
                    _emit_reals("Imag Part", kim[b].reshape(d, d))
                    w("</Spinor RDM Block>")
                w("</Kramers State Specific Spinor 1-RDMs>")
            if "kramers_transition_1rdm" in rdm:
                gkt = rdm["kramers_transition_1rdm"]
                t_b = np.asarray(gkt["bra_state"][:], dtype=np.int64) + shift
                t_k = np.asarray(gkt["ket_state"][:], dtype=np.int64) + shift
                tdm_d = int(gkt["dimension"][()])
                tre = np.asarray(gkt["re"][:], dtype=np.float64)
                tim = np.asarray(gkt["im"][:], dtype=np.float64)
                w("<Kramers Transition Spinor 1-RDMs>")
                for b in range(len(t_b)):
                    w("<Spinor TDM Block>")
                    w(f" {int(t_b[b])}  {int(t_k[b])}  {tdm_d}")
                    _emit_reals("Real Part", tre[b].reshape(tdm_d, tdm_d))
                    _emit_reals("Imag Part", tim[b].reshape(tdm_d, tdm_d))
                    w("</Spinor TDM Block>")
                w("</Kramers Transition Spinor 1-RDMs>")
            w("</Relativistic 4c and X2C Spinor Blocks>")

        w("<End of WFX File>")

    out_p = Path(wfx_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text("\n".join(lines) + "\n", encoding="utf-8")


def verify_aimh5_against_wfx(
    wfx_path: Union[str, Path],
    h5_path: Union[str, Path],
    mol_id: Optional[str] = None,
    atol: float = 1e-12,
    rtol: float = 1e-12,
) -> Dict[str, Any]:
    """Assert canonical 14-group AIM HDF5 (aimh5 v1.0, libver V110) parity against a .wfx file."""
    h5_p, parsed_mol_id = split_h5_target(h5_path, mol_id)
    mol_id = parsed_mol_id

    text = Path(wfx_path).read_text(encoding="utf-8")
    block_map = dict(_extract_top_tags(text))

    n_nuc = int(block_map["Number of Nuclei"].strip())
    n_prim_l = int(block_map["Number of Primitives"].strip())
    n_elec = float(block_map["Number of Electrons"].strip())
    nuc_coords = _parse_wfx_floats(block_map["Nuclear Cartesian Coordinates"]).reshape(n_nuc, 3)
    p_ctr_l_1 = np.fromstring(block_map["Primitive Centers"], sep=" ", dtype=np.int32)
    p_type_l = np.fromstring(block_map["Primitive Types"], sep=" ", dtype=np.int32)
    p_exp_l = _parse_wfx_floats(block_map["Primitive Exponents"])
    exp_lmn_l = _decode_lxyz_for_prims(block_map.get("Primitive Exponents Lx Ly Lz"), p_type_l, n_prim_l)
    n_occ = (
        int(block_map["Number of Occupied Molecular Orbitals"].strip())
        if "Number of Occupied Molecular Orbitals" in block_map
        else 0
    )

    with h5py.File(h5_p, "r") as hf:
        root = _open_aimh5_mol_root_ro(hf, mol_id)
        fmt = _decode_h5_str(root.attrs.get("format", ""))
        fmt_name = _decode_h5_str(root.attrs.get("format_name", ""))
        fmt_ver = _decode_h5_str(root.attrs.get("format_version", ""))
        lv_attr = _decode_h5_str(root.attrs.get("hdf5_libver", ""))
        units_attr = _decode_h5_str(root.attrs.get("units", ""))
        idx_base = int(root.attrs.get("index_base", -1))

        if fmt != "aimh5":
            raise AssertionError(f"{h5_p}: expected format='aimh5', got {fmt!r}")
        if fmt_name != "AIM HDF5":
            raise AssertionError(f"{h5_p}: expected format_name='AIM HDF5', got {fmt_name!r}")
        if fmt_ver != "1.0.0":
            raise AssertionError(f"{h5_p}: expected format_version='1.0.0', got {fmt_ver!r}")
        if lv_attr.lower() != "v110":
            raise AssertionError(f"{h5_p}: expected hdf5_libver='v110', got {lv_attr!r}")
        if units_attr != "hartree_atomic_units":
            raise AssertionError(f"{h5_p}: expected units='hartree_atomic_units', got {units_attr!r}")
        if idx_base != 0:
            raise AssertionError(f"{h5_p}: expected index_base=0, got {idx_base!r}")

        missing_grps = set(AIMH5_CANONICAL_GROUPS) - set(root.keys())
        if missing_grps:
            raise AssertionError(f"{h5_p}: missing canonical AIM HDF5 groups: {sorted(missing_grps)}")

        geom = root["geometry"]
        sys_g = root["system"]
        bas = root["basis"]
        orb = root["orbitals"]
        rdm = root["rdm"]
        g_int = root["integrals"]

        if int(geom["n_atoms"][()]) != n_nuc:
            raise AssertionError("geometry/n_atoms mismatch")
        if int(round(float(sys_g["n_electrons"][()]))) != int(round(n_elec)):
            raise AssertionError("system/n_electrons mismatch")
        if not np.allclose(geom["coordinates_bohr"][:], nuc_coords, atol=atol, rtol=rtol):
            raise AssertionError("geometry/coordinates_bohr mismatch")

        bas_key = "electronic_scalar/unrolled_primitives" if "electronic_scalar/unrolled_primitives" in bas else "electronic_large/unrolled_primitives"
        elu = bas[bas_key]
        if int(elu["n_primitives"][()]) != n_prim_l:
            raise AssertionError("basis n_primitives mismatch")
        if not np.array_equal(np.asarray(elu["center_index"][:], dtype=np.int32), p_ctr_l_1 - 1):
            raise AssertionError("basis center_index (0-based) mismatch")
        got_lmn_l = np.column_stack([elu["lx"][:], elu["ly"][:], elu["lz"][:]])
        if not np.array_equal(got_lmn_l, exp_lmn_l):
            raise AssertionError("basis lx/ly/lz mismatch")
        if not np.allclose(elu["exponents"][:], p_exp_l, atol=atol, rtol=rtol):
            raise AssertionError("basis exponents mismatch")

        if n_occ > 0:
            if int(orb["mo_count"][()]) != n_occ:
                raise AssertionError("orbitals/mo_count mismatch")
            occ_no = _parse_wfx_floats(block_map["Molecular Orbital Occupation Numbers"])
            if not np.allclose(orb["occupations"][:], occ_no, atol=atol, rtol=rtol):
                raise AssertionError("orbitals/occupations mismatch")
            mo_c = _parse_mo_coef_blocks(block_map["Molecular Orbital Primitive Coefficients"], n_occ, n_prim_l)
            if not np.allclose(orb["prim_coeffs_re"][:], mo_c, atol=atol, rtol=rtol):
                raise AssertionError("orbitals/prim_coeffs_re mismatch")

        if "Energy = T + Vne + Vee + Vnn" in block_map:
            e_ref = float(block_map["Energy = T + Vne + Vee + Vnn"].strip())
            if not np.isclose(float(sys_g["energy_hartree"][()]), e_ref, atol=atol, rtol=rtol):
                raise AssertionError("system/energy_hartree mismatch")

        if int(g_int["has_integrals"][()]) == 1 and "one_electron/overlap" in g_int:
            s_ov = np.asarray(g_int["one_electron/overlap"][:], dtype=np.float64)
            if s_ov.ndim != 2 or s_ov.shape[0] != s_ov.shape[1] or not np.allclose(s_ov, s_ov.T, atol=1e-10, rtol=1e-10):
                raise AssertionError("integrals/one_electron/overlap shape or symmetry mismatch")

        n_rdm = int(rdm["state_specific_1rdm/block_count"][()]) if "state_specific_1rdm" in rdm else 0
        n_a2 = int(rdm["active_2rdm/block_count"][()]) if "active_2rdm" in rdm else 0

    return {
        "aimh5_path": os.fspath(h5_p),
        "molecule_id": mol_id,
        "format": "aimh5",
        "format_version": "1.0.0",
        "hdf5_libver": "v110",
        "n_atoms": n_nuc,
        "n_primitives": n_prim_l,
        "n_mo": n_occ,
        "n_state_specific_1rdm": n_rdm,
        "n_active_2rdm": n_a2,
        "verified": True,
    }


def export_openmolcas_h5_to_aimh5(
    out_aimh5: Union[str, Path],
    scf_h5: Optional[Union[str, Path]] = None,
    rasscf_h5: Optional[Union[str, Path]] = None,
    rassi_h5: Optional[Union[str, Path]] = None,
    mclr_h5: Optional[Union[str, Path]] = None,
    krgas_h5: Optional[Union[str, Path]] = None,
    mol_id: Optional[str] = None,
    keep_wfx: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Export an OpenMolcas HDF5 checkpoint bundle into canonical 14-group AIM HDF5 and verify parity."""
    import tempfile
    import molcas_to_wfx as m2w

    h5_p, parsed_mol_id = split_h5_target(out_aimh5, mol_id)
    mol_id = parsed_mol_id

    if keep_wfx is not None:
        wfx_tmp = Path(keep_wfx)
        cleanup_wfx = False
    else:
        fd, tmp_name = tempfile.mkstemp(prefix="molcas_aimh5_", suffix=".wfx")
        os.close(fd)
        wfx_tmp = Path(tmp_name)
        cleanup_wfx = True

    try:
        src_h5: Optional[Path] = None
        if krgas_h5:
            src_h5 = Path(krgas_h5)
            m2w.export_krgas_h5_to_wfx(os.fspath(src_h5), os.fspath(wfx_tmp))
        elif rassi_h5:
            src_h5 = Path(rassi_h5)
            m2w.export_h5_to_wfx(
                rassi_h5=os.fspath(src_h5),
                out_wfx=os.fspath(wfx_tmp),
                rasscf_h5=os.fspath(rasscf_h5) if rasscf_h5 else None,
                mclr_h5=os.fspath(mclr_h5) if mclr_h5 else None,
            )
        elif rasscf_h5:
            src_h5 = Path(rasscf_h5)
            m2w.export_rasscf_h5_to_wfx(os.fspath(src_h5), os.fspath(wfx_tmp))
        elif scf_h5:
            src_h5 = Path(scf_h5)
            m2w.export_scf_h5_to_wfx(os.fspath(src_h5), os.fspath(wfx_tmp))
        else:
            raise ValueError("Provide krgas_h5, rassi_h5, rasscf_h5, or scf_h5")

        ao_ints = extract_ao_integrals_from_molcas_h5(src_h5)
        if not ao_ints.get("overlap") is not None and rasscf_h5 and Path(rasscf_h5).is_file():
            ao_ints = extract_ao_integrals_from_molcas_h5(rasscf_h5)
        write_aimh5_from_wfx(wfx_tmp, h5_p, mol_id=mol_id, ao_integrals=ao_ints)
        return verify_aimh5_against_wfx(wfx_tmp, h5_p, mol_id=mol_id)
    finally:
        if cleanup_wfx and wfx_tmp.exists():
            wfx_tmp.unlink()
