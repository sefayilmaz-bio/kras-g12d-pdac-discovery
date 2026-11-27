"""
01_structural_pocket_analysis.py
--------------------------------
Downloads real experimental X-ray / cryo-EM coordinates from RCSB PDB for 6 key
KRAS therapeutic structures — explicitly verifying the position-12 allele of EVERY
structure so G12D crystal structures are never conflated with G12C/G12V proxies:

  1. 7RPZ (1.30 A, X-ray)   — KRAS G12D (GDP, OFF) + MRTX1133 (Switch-II Pocket)
  2. 7T47 (1.27 A, X-ray)   — KRAS G12D (GppCp, ON) + MRTX1133 (Switch-II Pocket)
  3. 6GJ8 (1.65 A, X-ray)   — KRAS G12D (GppCp, ON) + BI-2852 (Switch-I/II Groove)
  4. 8QVU (2.24 A, X-ray)   — KRAS G12D C118S (GDP) + ACBI3 + pVHL:EloC:EloB (True G12D PROTAC Crystal)
  5. 8QU8 (3.50 A, cryo-EM) — KRAS G12V + ACBI3 + VHL/EloB/EloC/Cul2/Rbx1 (G12V Full-Cullin Reference)
  6. 8TBK (1.26 A, X-ray)   — KRAS G12C + RMC-7977 + Cyclophilin A (G12C Tri-Complex Structural Proxy)

SCIENTIFIC RIGOR NOTE:
  This script reports ONLY directly measured 3D crystallographic geometry
  (heavy-atom contacts <= 4.5 A, minimum distances in Angstroms, and ligand
  atom solvent exposure). It does NOT invent heuristic ddG or fold-Kd numbers,
  and explicitly notes that absence of direct steric contact does NOT rule out
  allosteric or pocket-specific resistance mutations.

Outputs (written to data/):
  - structural_summary.json
  - pocket_contacts.csv
  - resistance_contact_matrix.csv
  - protac_exit_vectors_7rpz.csv
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
STRUCT_DIR = ROOT / "structures"
DATA_DIR = ROOT / "data"
STRUCT_DIR.mkdir(exist_ok=True)
DATA_DIR.mkdir(exist_ok=True)

WATER_AND_COFACTORS = {
    "HOH", "WAT", "DOD", "MG", "MN", "CA", "ZN", "NA", "CL", "K", "SO4", "PO4",
    "GOL", "EDO", "PEG", "DMS", "ACT", "MES", "TRS", "CIT", "FMT", "ACE", "NME",
    "GDP", "GTP", "GCP", "GNP", "GSP", "ANP", "ATP", "ADP", "MPD", "BME", "PGE",
}

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE", "CSD", "SEP", "TPO", "PTR",
}

POLAR_ATOMS = {"N", "O", "F", "S"}
CHARGED_POS_RES = {"ARG", "LYS", "HIS"}
CHARGED_NEG_RES = {"ASP", "GLU"}
AROMATIC_RES = {"TYR", "PHE", "TRP", "HIS"}

STRUCTURES = [
    {
        "pdb_id": "7RPZ",
        "expected_allele": "G12D",
        "allele_role": "True KRAS G12D (GDP / OFF)",
        "label": "KRAS G12D (GDP / OFF) + MRTX1133",
        "pocket_type": "Switch-II Pocket (OFF-state)",
        "modality": "Non-Covalent Small Molecule",
    },
    {
        "pdb_id": "7T47",
        "expected_allele": "G12D",
        "allele_role": "True KRAS G12D (GppCp / ON)",
        "label": "KRAS G12D (GppCp / ON) + MRTX1133",
        "pocket_type": "Switch-II Pocket (ON-state)",
        "modality": "Non-Covalent Small Molecule",
    },
    {
        "pdb_id": "6GJ8",
        "expected_allele": "G12D",
        "allele_role": "True KRAS G12D (GppCp / ON)",
        "label": "KRAS G12D (GppCp / ON) + BI-2852",
        "pocket_type": "Switch-I/II Groove",
        "modality": "Switch-I/II Groove Probe",
    },
    {
        "pdb_id": "8QVU",
        "expected_allele": "G12D",
        "allele_role": "True KRAS G12D C118S (GDP) + VHL:EloC:EloB",
        "label": "KRAS G12D + ACBI3 + pVHL:EloC:EloB",
        "pocket_type": "Switch-II PROTAC Ternary (G12D Crystal)",
        "modality": "PROTAC Degrader",
    },
    {
        "pdb_id": "8QU8",
        "expected_allele": "G12V",
        "allele_role": "G12V Structural Reference (Full Cul2/Rbx1 Cryo-EM)",
        "label": "KRAS G12V + ACBI3 + VHL/Cul2/Rbx1",
        "pocket_type": "Switch-II PROTAC (G12V Cryo-EM Ref)",
        "modality": "PROTAC Reference (G12V)",
    },
    {
        "pdb_id": "8TBK",
        "expected_allele": "G12C",
        "allele_role": "G12C Structural Proxy (No public G12D CypA PDB)",
        "label": "KRAS G12C + RMC-7977 + CypA",
        "pocket_type": "Tri-Complex Interface (G12C Proxy)",
        "modality": "Molecular Glue Proxy (G12C)",
    },
]

# Literature-reported Switch-II resistance sites (Dilly et al. Cancer Discov 2024 PMID 38975874;
# Tanaka/Awad G12C/G12D Switch-II mutational spectra) + Switch-I/II effector-region control site (Y64)
RESISTANCE_SITES = [
    {"mut": "Y96D", "resseq": 96, "region": "Switch-II / alpha-3", "note": "Canonical Switch-II resistance site"},
    {"mut": "H95D/Q", "resseq": 95, "region": "Switch-II / alpha-3", "note": "Switch-II H-bond/pi-network site"},
    {"mut": "R68S", "resseq": 68, "region": "Switch-II rim", "note": "Cationic Switch-II rim anchor"},
    {"mut": "Q99L", "resseq": 99, "region": "Switch-II base", "note": "Switch-II floor contact site"},
    {"mut": "D12V", "resseq": 12, "region": "P-loop (Allele)", "note": "Asp12 selectivity handle"},
    {"mut": "Y64", "resseq": 64, "region": "Switch-II / Effector", "note": "Shared Switch-II & Tri-Complex effector contact"},
]


def download_structure(pdb_id: str) -> tuple[Path, str]:
    pdb_path = STRUCT_DIR / f"{pdb_id}.pdb"
    cif_path = STRUCT_DIR / f"{pdb_id}.cif"
    if pdb_path.exists() and pdb_path.stat().st_size > 1000:
        return pdb_path, "pdb"
    if cif_path.exists() and cif_path.stat().st_size > 1000:
        return cif_path, "cif"

    url_pdb = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    r = requests.get(url_pdb, timeout=30)
    if r.status_code == 200 and "ATOM  " in r.text:
        pdb_path.write_text(r.text, encoding="utf-8")
        return pdb_path, "pdb"

    url_cif = f"https://files.rcsb.org/download/{pdb_id}.cif"
    r = requests.get(url_cif, timeout=45)
    if r.status_code == 200 and "_atom_site." in r.text:
        cif_path.write_text(r.text, encoding="utf-8")
        return cif_path, "cif"

    raise RuntimeError(f"Could not download {pdb_id} in PDB or mmCIF format.")


def parse_pdb_atoms(path: Path) -> list[dict]:
    atoms = []
    with path.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            rec = line[:6].strip()
            if rec not in ("ATOM", "HETATM"):
                continue
            altloc = line[16].strip()
            if altloc not in ("", "A", "1"):
                continue
            atom_name = line[12:16].strip()
            resname = line[17:20].strip()
            chain = line[21].strip() or "A"
            try:
                resseq = int(line[22:26].strip())
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except ValueError:
                continue
            elem = line[76:78].strip().upper() if len(line) >= 78 else ""
            if not elem:
                elem = "".join(ch for ch in atom_name if ch.isalpha())[:1].upper()
            if elem == "H":
                continue
            atoms.append({
                "rec": rec, "name": atom_name, "resname": resname,
                "chain": chain, "resseq": resseq, "x": x, "y": y, "z": z, "elem": elem,
            })
    return atoms


def _tokenize_cif_line(line: str) -> list[str]:
    tokens = []
    i, n = 0, len(line)
    while i < n:
        while i < n and line[i] in " \t":
            i += 1
        if i >= n:
            break
        if line[i] in ("'", '"'):
            q = line[i]
            i += 1
            start = i
            while i < n and not (line[i] == q and (i + 1 == n or line[i + 1] in " \t\r\n")):
                i += 1
            tokens.append(line[start:i])
            i += 1
        else:
            start = i
            while i < n and line[i] not in " \t\r\n":
                i += 1
            tokens.append(line[start:i])
    return tokens


def parse_cif_atoms(path: Path) -> list[dict]:
    atoms = []
    cols = []
    with path.open("r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()

    i = 0
    while i < len(lines):
        if lines[i].strip() == "loop_":
            cols = []
            j = i + 1
            while j < len(lines) and lines[j].strip().startswith("_atom_site."):
                cols.append(lines[j].strip())
                j += 1
            if cols:
                i = j
                break
        i += 1

    if not cols:
        return atoms

    idx_map = {c: k for k, c in enumerate(cols)}
    g_i = idx_map.get("_atom_site.group_PDB")
    atom_i = idx_map.get("_atom_site.label_atom_id")
    alt_i = idx_map.get("_atom_site.label_alt_id")
    res_i = idx_map.get("_atom_site.label_comp_id")
    ch_i = idx_map.get("_atom_site.auth_asym_id", idx_map.get("_atom_site.label_asym_id"))
    seq_i = idx_map.get("_atom_site.auth_seq_id", idx_map.get("_atom_site.label_seq_id"))
    x_i = idx_map.get("_atom_site.Cartn_x")
    y_i = idx_map.get("_atom_site.Cartn_y")
    z_i = idx_map.get("_atom_site.Cartn_z")
    el_i = idx_map.get("_atom_site.type_symbol")

    while i < len(lines):
        raw = lines[i].strip()
        i += 1
        if not raw or raw.startswith("#") or raw.startswith("_") or raw == "loop_":
            if atoms:
                break
            continue
        toks = _tokenize_cif_line(raw)
        if len(toks) < len(cols):
            continue
        rec = toks[g_i]
        if rec not in ("ATOM", "HETATM"):
            continue
        alt = toks[alt_i] if alt_i is not None else "."
        if alt not in (".", "?", "A", "1"):
            continue
        elem = toks[el_i].upper() if el_i is not None else "C"
        if elem == "H":
            continue
        try:
            resseq = int(toks[seq_i]) if toks[seq_i] not in (".", "?") else 0
            x, y, z = float(toks[x_i]), float(toks[y_i]), float(toks[z_i])
        except ValueError:
            continue
        atoms.append({
            "rec": rec, "name": toks[atom_i], "resname": toks[res_i],
            "chain": toks[ch_i], "resseq": resseq, "x": x, "y": y, "z": z, "elem": elem,
        })
    return atoms


def identify_kras_chain(atoms: list[dict]) -> str:
    chain_res: dict[str, dict[int, str]] = {}
    for a in atoms:
        if a["rec"] == "ATOM" and a["resname"] in STANDARD_AA:
            chain_res.setdefault(a["chain"], {})[a["resseq"]] = a["resname"]

    best_chain, best_score = "", -1
    signatures = [
        (10, {"GLY"}), (11, {"ALA"}), (12, {"ASP", "CYS", "GLY", "VAL"}),
        (13, {"GLY"}), (15, {"GLY"}), (16, {"LYS"}), (35, {"THR"}),
        (57, {"ASP"}), (61, {"GLN", "HIS"}), (68, {"ARG"}), (95, {"HIS"}), (96, {"TYR"}),
    ]
    for ch, rmap in chain_res.items():
        score = sum(1 for pos, allowed in signatures if rmap.get(pos) in allowed)
        if score > best_score:
            best_score, best_chain = score, ch
    return best_chain


def identify_primary_ligand(atoms: list[dict], kras_atoms: list[dict]) -> tuple[str, str, int, list[dict]]:
    kras_xyz = np.array([[a["x"], a["y"], a["z"]] for a in kras_atoms], dtype=float)
    groups: dict[tuple[str, str, int], list[dict]] = {}
    for a in atoms:
        if a["rec"] == "HETATM" and a["resname"] not in WATER_AND_COFACTORS:
            groups.setdefault((a["resname"], a["chain"], a["resseq"]), []).append(a)

    best_key, best_rank = None, (-1, -1.0)
    for key, lig_atoms in groups.items():
        if len(lig_atoms) < 10:
            continue
        l_xyz = np.array([[a["x"], a["y"], a["z"]] for a in lig_atoms], dtype=float)
        dists = np.linalg.norm(kras_xyz[:, None, :] - l_xyz[None, :, :], axis=2)
        min_d = float(dists.min())
        contacts = int((dists.min(axis=1) <= 4.5).sum())
        if min_d <= 5.0:
            rank = (len(lig_atoms) + contacts, -min_d)
            if rank > best_rank:
                best_rank, best_key = rank, key

    if best_key is None:
        return ("NONE", "", 0, [])
    return (best_key[0], best_key[1], best_key[2], groups[best_key])


def analyze_structure(spec: dict) -> tuple[dict, list[dict], list[dict]]:
    pdb_id = spec["pdb_id"]
    path, fmt = download_structure(pdb_id)
    meta_r = requests.get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", timeout=15)
    meta = meta_r.json() if meta_r.status_code == 200 else {}
    resolution = meta.get("rcsb_entry_info", {}).get("resolution_combined", [None])[0]
    title = meta.get("struct", {}).get("title", spec["label"])

    atoms = parse_pdb_atoms(path) if fmt == "pdb" else parse_cif_atoms(path)
    kras_chain = identify_kras_chain(atoms)
    kras_atoms = [a for a in atoms if a["rec"] == "ATOM" and a["chain"] == kras_chain and a["resname"] in STANDARD_AA]

    lig_name, lig_chain, lig_resseq, lig_atoms = identify_primary_ligand(atoms, kras_atoms)
    if not lig_atoms:
        raise RuntimeError(f"No primary drug ligand identified in {pdb_id}")

    lig_xyz = np.array([[a["x"], a["y"], a["z"]] for a in lig_atoms], dtype=float)
    kras_xyz = np.array([[a["x"], a["y"], a["z"]] for a in kras_atoms], dtype=float)

    res_map: dict[tuple[int, str], list[dict]] = {}
    for a in kras_atoms:
        res_map.setdefault((a["resseq"], a["resname"]), []).append(a)

    res12 = next((rn for (rs, rn) in res_map if rs == 12), "UNK")
    allele_map = {"ASP": "G12D", "VAL": "G12V", "CYS": "G12C", "GLY": "WT (G12)"}
    verified_allele = allele_map.get(res12, f"G12? ({res12})")
    if verified_allele != spec["expected_allele"]:
        raise RuntimeError(f"Allele mismatch on {pdb_id}: expected {spec['expected_allele']}, found {verified_allele}")

    contact_rows = []
    for (resseq, resname), r_atoms in sorted(res_map.items()):
        r_xyz = np.array([[a["x"], a["y"], a["z"]] for a in r_atoms], dtype=float)
        dmat = np.linalg.norm(r_xyz[:, None, :] - lig_xyz[None, :, :], axis=2)
        min_d = float(dmat.min())
        if min_d <= 4.5:
            n_contacts = int((dmat <= 4.5).sum())
            min_idx = np.unravel_index(int(np.argmin(dmat)), dmat.shape)
            pa, la = r_atoms[min_idx[0]], lig_atoms[min_idx[1]]

            polar_d = np.inf
            for ii, ra in enumerate(r_atoms):
                if ra["elem"] in POLAR_ATOMS:
                    for jj, lga in enumerate(lig_atoms):
                        if lga["elem"] in POLAR_ATOMS and dmat[ii, jj] < polar_d:
                            polar_d = float(dmat[ii, jj])

            if resseq == 12 and resname == "ASP" and polar_d <= 3.6:
                itype = "Salt Bridge / Electrostatic (Asp12)"
            elif (resname in CHARGED_POS_RES or resname in CHARGED_NEG_RES) and polar_d <= 3.5:
                itype = "Salt Bridge / Polar Contact"
            elif polar_d <= 3.5:
                itype = "Hydrogen Bond (<3.5 A)"
            elif resname in AROMATIC_RES and min_d <= 4.1:
                itype = "Aromatic / Pi Contact"
            else:
                itype = "Hydrophobic / vdW"

            contact_rows.append({
                "pdb_id": pdb_id,
                "verified_allele": verified_allele,
                "pocket_type": spec["pocket_type"],
                "ligand_id": lig_name,
                "kras_chain": kras_chain,
                "resseq": resseq,
                "resname": resname,
                "min_dist_A": round(min_d, 2),
                "n_heavy_contacts_4p5A": n_contacts,
                "closest_protein_atom": pa["name"],
                "closest_ligand_atom": la["name"],
                "interaction_type": itype,
            })

    partner_chains = sorted({
        a["chain"] for a in atoms
        if a["rec"] == "ATOM" and a["chain"] != kras_chain and a["resname"] in STANDARD_AA
    })
    partner_contacts = 0
    kras_lysines_near_partner = []
    if partner_chains:
        p_atoms = [a for a in atoms if a["rec"] == "ATOM" and a["chain"] in partner_chains and a["resname"] in STANDARD_AA]
        p_xyz = np.array([[a["x"], a["y"], a["z"]] for a in p_atoms], dtype=float)
        lp_dist = np.linalg.norm(p_xyz[:, None, :] - lig_xyz[None, :, :], axis=2)
        partner_contacts = int((lp_dist.min(axis=1) <= 4.5).sum())

        for (resseq, resname), r_atoms in sorted(res_map.items()):
            if resname == "LYS":
                nz = [a for a in r_atoms if a["name"] == "NZ"] or r_atoms
                k_xyz = np.array([[nz[0]["x"], nz[0]["y"], nz[0]["z"]]], dtype=float)
                d_partner = float(np.linalg.norm(p_xyz - k_xyz, axis=1).min())
                if d_partner <= 22.0:
                    kras_lysines_near_partner.append({"lys_resseq": resseq, "min_dist_to_partner_A": round(d_partner, 2)})

    exit_vector_rows = []
    if pdb_id == "7RPZ":
        kras_center = kras_xyz.mean(axis=0)
        for idx, la in enumerate(lig_atoms):
            lpt = np.array([la["x"], la["y"], la["z"]], dtype=float)
            dists_to_prot = np.linalg.norm(kras_xyz - lpt, axis=1)
            min_prot_d = float(dists_to_prot.min())
            crowd_6A = int((dists_to_prot <= 6.0).sum())
            crowd_8A = int((dists_to_prot <= 8.0).sum())
            radial_dist = float(np.linalg.norm(lpt - kras_center))
            # Geometric crowding index (purely structural, not binding-energy prediction)
            exposure_score = max(0.0, min(100.0, (1.0 - crowd_6A / 28.0) * 65.0 + min(35.0, (radial_dist - 10.0) * 3.2)))
            exit_vector_rows.append({
                "pdb_id": pdb_id,
                "ligand_id": lig_name,
                "atom_index": idx + 1,
                "atom_name": la["name"],
                "element": la["elem"],
                "x": round(la["x"], 3),
                "y": round(la["y"], 3),
                "z": round(la["z"], 3),
                "min_protein_dist_A": round(min_prot_d, 2),
                "protein_atoms_within_6A": crowd_6A,
                "protein_atoms_within_8A": crowd_8A,
                "radial_dist_from_core_A": round(radial_dist, 2),
                "geometric_exposure_index": round(exposure_score, 1),
            })

    asp12_row = next((c for c in contact_rows if c["resseq"] == 12), None)
    summary = {
        "pdb_id": pdb_id,
        "resolution_A": resolution,
        "title": title,
        "verified_allele": verified_allele,
        "allele_role": spec["allele_role"],
        "pocket_type": spec["pocket_type"],
        "modality": spec["modality"],
        "kras_chain": kras_chain,
        "residue_12": res12,
        "ligand_id": lig_name,
        "ligand_heavy_atoms": len(lig_atoms),
        "contacting_kras_residues": len(contact_rows),
        "total_kras_ligand_contacts_4p5A": int(sum(c["n_heavy_contacts_4p5A"] for c in contact_rows)),
        "pos12_min_dist_A": asp12_row["min_dist_A"] if asp12_row else None,
        "pos12_interaction": asp12_row["interaction_type"] if asp12_row else "No direct contact (>4.5 A)",
        "partner_chains": partner_chains,
        "partner_ligand_contact_atoms": partner_contacts,
        "kras_lysines_near_partner": kras_lysines_near_partner,
        "top_anchor_residues": [
            f"{c['resname']}{c['resseq']} ({c['min_dist_A']} A, {c['n_heavy_contacts_4p5A']} cnt)"
            for c in sorted(contact_rows, key=lambda r: (-r["n_heavy_contacts_4p5A"], r["min_dist_A"]))[:8]
        ],
    }
    return summary, contact_rows, exit_vector_rows


def build_measured_contact_matrix(all_contacts: list[dict], summaries: list[dict]) -> pd.DataFrame:
    """Pure directly measured crystallographic contact matrix (NO heuristic ddG or fold-Kd fabrication)."""
    df_c = pd.DataFrame(all_contacts)
    rows = []
    for s in summaries:
        pid = s["pdb_id"]
        sub = df_c[df_c["pdb_id"] == pid]
        total_contacts = max(1, int(sub["n_heavy_contacts_4p5A"].sum()))

        for m in RESISTANCE_SITES:
            hit = sub[sub["resseq"] == m["resseq"]]
            if len(hit) == 0:
                min_d = None
                n_cnt = 0
                share = 0.0
                tier = "No Direct Contact (>4.5 A; allosteric effects not modeled)"
            else:
                r = hit.iloc[0]
                min_d = float(r["min_dist_A"])
                n_cnt = int(r["n_heavy_contacts_4p5A"])
                share = round((n_cnt / total_contacts) * 100.0, 1)
                if min_d <= 3.5 and n_cnt >= 15:
                    tier = "Heavy Direct Contact (<=3.5 A, >=15 pairs)"
                elif min_d <= 3.8 or n_cnt >= 8:
                    tier = "Direct Pocket Contact (<=4.5 A)"
                else:
                    tier = "Peripheral Contact (<=4.5 A)"

            rows.append({
                "pdb_id": pid,
                "verified_allele": s["verified_allele"],
                "pocket_type": s["pocket_type"],
                "ligand_id": s["ligand_id"],
                "site_label": m["mut"],
                "resseq": m["resseq"],
                "region": m["region"],
                "min_dist_A": min_d,
                "contacts_4p5A": n_cnt,
                "contact_share_pct": share,
                "measured_contact_tier": tier,
            })
    return pd.DataFrame(rows)


def main():
    print("=== [01] Verified Structural & Binding-Pocket Geometry (RCSB PDB) ===")
    summaries, all_contacts, exit_vectors = [], [], []

    for spec in STRUCTURES:
        print(f"  Analyzing {spec['pdb_id']} [{spec['allele_role']}]...")
        summary, contacts, ev = analyze_structure(spec)
        summaries.append(summary)
        all_contacts.extend(contacts)
        exit_vectors.extend(ev)
        print(
            f"    -> Verified allele={summary['verified_allele']} (chain {summary['kras_chain']}), "
            f"Ligand={summary['ligand_id']} ({summary['ligand_heavy_atoms']} heavy atoms), "
            f"Contacts={summary['contacting_kras_residues']} res / {summary['total_kras_ligand_contacts_4p5A']} pairs, "
            f"Pos12 min={summary['pos12_min_dist_A']} A"
        )

    contact_mat = build_measured_contact_matrix(all_contacts, summaries)
    ev_df = pd.DataFrame(exit_vectors).sort_values("geometric_exposure_index", ascending=False)

    (DATA_DIR / "structural_summary.json").write_text(json.dumps(summaries, indent=2), encoding="utf-8")
    pd.DataFrame(all_contacts).to_csv(DATA_DIR / "pocket_contacts.csv", index=False)
    contact_mat.to_csv(DATA_DIR / "resistance_contact_matrix.csv", index=False)
    ev_df.to_csv(DATA_DIR / "protac_exit_vectors_7rpz.csv", index=False)

    # Remove deprecated heuristic ddG file if it exists
    old_file = DATA_DIR / "resistance_vulnerability_matrix.csv"
    if old_file.exists():
        old_file.unlink()

    print(f"  Saved structural_summary.json (6 structures), pocket_contacts.csv ({len(all_contacts)} rows), "
          f"resistance_contact_matrix.csv ({len(contact_mat)} rows), protac_exit_vectors_7rpz.csv ({len(ev_df)} rows).")


if __name__ == "__main__":
    main()
