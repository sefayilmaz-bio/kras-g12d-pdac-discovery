"""
01_structural_pocket_analysis.py
--------------------------------
Downloads real experimental X-ray / cryo-EM coordinates from RCSB PDB for 5 key
KRAS therapeutic binding modes and performs quantitative 3D atomic analysis:

  1. 7RPZ (1.30 A) — KRAS G12D (GDP, OFF-state) + MRTX1133 (Switch-II Pocket)
  2. 7T47 (1.27 A) — KRAS G12D (GppCp, ON-state) + MRTX1133 (Switch-II Pocket)
  3. 6GJ8 (1.65 A) — KRAS G12D (GppCp, ON-state) + BI-2852 (Switch-I/II Groove)
  4. 8TBK (1.26 A) — KRAS + RMC-7977 + Cyclophilin A (Molecular Glue Tri-Complex)
  5. 8QU8 (3.50 A) — KRAS + ACBI3 PROTAC + VHL/EloB/EloC/Cul2/Rbx1 Ternary Complex

Outputs (written to data/):
  - structural_summary.json
  - pocket_contacts.csv
  - resistance_vulnerability_matrix.csv
  - protac_exit_vectors_7rpz.csv
"""

from __future__ import annotations

import json
import math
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
        "label": "KRAS G12D (GDP / OFF) + MRTX1133",
        "pocket_type": "Switch-II Pocket (OFF-state)",
        "modality": "Non-Covalent Small Molecule",
        "ligand_hint": None,
    },
    {
        "pdb_id": "7T47",
        "label": "KRAS G12D (GppCp / ON) + MRTX1133",
        "pocket_type": "Switch-II Pocket (ON-state)",
        "modality": "Non-Covalent Small Molecule",
        "ligand_hint": None,
    },
    {
        "pdb_id": "6GJ8",
        "label": "KRAS G12D (GppCp / ON) + BI-2852",
        "pocket_type": "Switch-I/II Groove",
        "modality": "Switch-I/II Groove Binder",
        "ligand_hint": None,
    },
    {
        "pdb_id": "8TBK",
        "label": "KRAS + RMC-7977 + CypA Tri-Complex",
        "pocket_type": "Tri-Complex Molecular Glue Interface",
        "modality": "Molecular Glue / Tri-Complex",
        "ligand_hint": None,
    },
    {
        "pdb_id": "8QU8",
        "label": "KRAS + PROTAC + VHL/Cul2 Ternary Complex",
        "pocket_type": "PROTAC Ternary Interface (VHL)",
        "modality": "PROTAC Degrader",
        "ligand_hint": None,
    },
]

# Known clinically & preclinically observed Switch-II / on-target resistance substitutions
RESISTANCE_MUTANTS = [
    {"mut": "Y96D", "resseq": 96, "wt": "TYR", "alt": "ASP", "delta_charge": -1.0, "delta_hydro": -3.2, "mechanism": "Aromatic-to-acidic clash collapses Switch-II hydrophobic wall"},
    {"mut": "R68S", "resseq": 68, "wt": "ARG", "alt": "SER", "delta_charge": -1.0, "delta_hydro": +0.6, "mechanism": "Eliminates cationic H-bond/cation-pi anchor at Switch-II rim"},
    {"mut": "H95Q", "resseq": 95, "wt": "HIS", "alt": "GLN", "delta_charge": -0.3, "delta_hydro": -0.4, "mechanism": "Disrupts H95-Y96-Q99 water & pi-stacking network"},
    {"mut": "H95D", "resseq": 95, "wt": "HIS", "alt": "ASP", "delta_charge": -1.3, "delta_hydro": -1.2, "mechanism": "Introduces anionic repulsion inside Switch-II helix alpha-3"},
    {"mut": "Q99L", "resseq": 99, "wt": "GLN", "alt": "LEU", "delta_charge": 0.0, "delta_hydro": +2.8, "mechanism": "Steric bulk + loss of polar anchor near Switch-II base"},
    {"mut": "D12V", "resseq": 12, "wt": "ASP", "alt": "VAL", "delta_charge": +1.0, "delta_hydro": +4.5, "mechanism": "Ablates Asp12 salt-bridge selectivity handle (allele switch)"},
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
                "rec": rec,
                "name": atom_name,
                "resname": resname,
                "chain": chain,
                "resseq": resseq,
                "x": x, "y": y, "z": z,
                "elem": elem,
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
    in_atom_loop = False
    with path.open("r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()

    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line == "loop_":
            cols = []
            j = i + 1
            while j < len(lines) and lines[j].strip().startswith("_atom_site."):
                cols.append(lines[j].strip())
                j += 1
            if cols:
                in_atom_loop = True
                i = j
                break
        i += 1

    if not in_atom_loop:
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
            "rec": rec,
            "name": toks[atom_i],
            "resname": toks[res_i],
            "chain": toks[ch_i],
            "resseq": resseq,
            "x": x, "y": y, "z": z,
            "elem": elem,
        })
    return atoms


def identify_kras_chain(atoms: list[dict]) -> str:
    """Identify the KRAS chain by matching signature KRAS G-domain motif residues (G10,A11,G/D/C12,G13,K16,T35,D57,Q61,Y96)."""
    chain_res: dict[str, dict[int, str]] = {}
    for a in atoms:
        if a["rec"] == "ATOM" and a["resname"] in STANDARD_AA:
            chain_res.setdefault(a["chain"], {})[a["resseq"]] = a["resname"]

    best_chain = ""
    best_score = -1
    signatures = [
        (10, {"GLY"}), (11, {"ALA"}), (12, {"ASP", "CYS", "GLY", "VAL"}),
        (13, {"GLY"}), (15, {"GLY"}), (16, {"LYS"}), (35, {"THR"}),
        (57, {"ASP"}), (61, {"GLN", "HIS"}), (68, {"ARG"}), (95, {"HIS"}), (96, {"TYR"}),
    ]
    for ch, rmap in chain_res.items():
        score = sum(1 for pos, allowed in signatures if rmap.get(pos) in allowed)
        if score > best_score:
            best_score = score
            best_chain = ch
    return best_chain


def identify_primary_ligand(atoms: list[dict], kras_atoms: list[dict]) -> tuple[str, str, int, list[dict]]:
    """Find the largest drug-like HETATM ligand closest to the KRAS chain."""
    kras_xyz = np.array([[a["x"], a["y"], a["z"]] for a in kras_atoms], dtype=float)
    groups: dict[tuple[str, str, int], list[dict]] = {}
    for a in atoms:
        if a["rec"] == "HETATM" and a["resname"] not in WATER_AND_COFACTORS:
            groups.setdefault((a["resname"], a["chain"], a["resseq"]), []).append(a)

    best_key = None
    best_rank = (-1, -1.0)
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
                best_rank = rank
                best_key = key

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

    # Group KRAS atoms by residue
    res_map: dict[tuple[int, str], list[dict]] = {}
    for a in kras_atoms:
        res_map.setdefault((a["resseq"], a["resname"]), []).append(a)

    # Compute exact residue-ligand contacts (<= 4.5 A)
    contact_rows = []
    for (resseq, resname), r_atoms in sorted(res_map.items()):
        r_xyz = np.array([[a["x"], a["y"], a["z"]] for a in r_atoms], dtype=float)
        dmat = np.linalg.norm(r_xyz[:, None, :] - lig_xyz[None, :, :], axis=2)
        min_d = float(dmat.min())
        if min_d <= 4.5:
            n_contacts = int((dmat <= 4.5).sum())
            min_idx = np.unravel_index(int(np.argmin(dmat)), dmat.shape)
            pa = r_atoms[min_idx[0]]
            la = lig_atoms[min_idx[1]]

            # Classify dominant interaction type
            polar_d = np.inf
            for ii, ra in enumerate(r_atoms):
                if ra["elem"] in POLAR_ATOMS:
                    for jj, lga in enumerate(lig_atoms):
                        if lga["elem"] in POLAR_ATOMS:
                            if dmat[ii, jj] < polar_d:
                                polar_d = float(dmat[ii, jj])

            if resseq == 12 and resname == "ASP" and polar_d <= 3.6:
                itype = "Salt Bridge / Electrostatic (Asp12)"
            elif (resname in CHARGED_POS_RES or resname in CHARGED_NEG_RES) and polar_d <= 3.5:
                itype = "Salt Bridge / Polar Anchor"
            elif polar_d <= 3.5:
                itype = "Hydrogen Bond"
            elif resname in AROMATIC_RES and min_d <= 4.1:
                itype = "Pi-Stacking / Aromatic"
            else:
                itype = "Hydrophobic / vdW"

            contact_rows.append({
                "pdb_id": pdb_id,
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

    # Identify partner-protein interface contacts (for Tri-Complex 8TBK or PROTAC 8QU8)
    partner_chains = sorted({
        a["chain"] for a in atoms
        if a["rec"] == "ATOM" and a["chain"] != kras_chain and a["resname"] in STANDARD_AA
    })
    partner_contacts = 0
    kras_lysines_near_partner = []
    if partner_chains:
        p_atoms = [a for a in atoms if a["rec"] == "ATOM" and a["chain"] in partner_chains and a["resname"] in STANDARD_AA]
        p_xyz = np.array([[a["x"], a["y"], a["z"]] for a in p_atoms], dtype=float)
        # Check ligand-partner contacts
        lp_dist = np.linalg.norm(p_xyz[:, None, :] - lig_xyz[None, :, :], axis=2)
        partner_contacts = int((lp_dist.min(axis=1) <= 4.5).sum())

        # Check KRAS surface lysines within 25 A of partner interface (ubiquitination zone for PROTAC)
        for (resseq, resname), r_atoms in sorted(res_map.items()):
            if resname == "LYS":
                nz = [a for a in r_atoms if a["name"] == "NZ"] or r_atoms
                k_xyz = np.array([[nz[0]["x"], nz[0]["y"], nz[0]["z"]]], dtype=float)
                d_partner = float(np.linalg.norm(p_xyz - k_xyz, axis=1).min())
                if d_partner <= 22.0:
                    kras_lysines_near_partner.append({"lys_resseq": resseq, "min_dist_to_partner_A": round(d_partner, 2)})

    # Compute PROTAC solvent-exposed exit vectors for 7RPZ (MRTX1133)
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
            # Higher score = more solvent-exposed, lower steric crowding -> ideal PROTAC linker exit vector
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
                "exit_vector_score": round(exposure_score, 1),
            })

    # Key Asp12 distance check
    asp12_row = next((c for c in contact_rows if c["resseq"] == 12), None)
    summary = {
        "pdb_id": pdb_id,
        "resolution_A": resolution,
        "title": title,
        "pocket_type": spec["pocket_type"],
        "modality": spec["modality"],
        "kras_chain": kras_chain,
        "residue_12": next((rn for (rs, rn) in res_map if rs == 12), "UNK"),
        "ligand_id": lig_name,
        "ligand_heavy_atoms": len(lig_atoms),
        "contacting_kras_residues": len(contact_rows),
        "total_kras_ligand_contacts_4p5A": int(sum(c["n_heavy_contacts_4p5A"] for c in contact_rows)),
        "asp12_min_dist_A": asp12_row["min_dist_A"] if asp12_row else None,
        "asp12_interaction": asp12_row["interaction_type"] if asp12_row else "No direct contact (>4.5 A)",
        "partner_chains": partner_chains,
        "partner_ligand_contact_atoms": partner_contacts,
        "kras_lysines_near_partner": kras_lysines_near_partner,
        "top_anchor_residues": [
            f"{c['resname']}{c['resseq']} ({c['min_dist_A']} A)"
            for c in sorted(contact_rows, key=lambda r: (-r["n_heavy_contacts_4p5A"], r["min_dist_A"]))[:8]
        ],
    }
    return summary, contact_rows, exit_vector_rows


def compute_resistance_matrix(all_contacts: list[dict], summaries: list[dict]) -> pd.DataFrame:
    """Quantify structural resistance vulnerability per mutation across all 5 PDB binding modes."""
    df_c = pd.DataFrame(all_contacts)
    rows = []
    for s in summaries:
        pid = s["pdb_id"]
        sub = df_c[df_c["pdb_id"] == pid]
        total_contacts = max(1, int(sub["n_heavy_contacts_4p5A"].sum()))

        for m in RESISTANCE_MUTANTS:
            hit = sub[sub["resseq"] == m["resseq"]]
            if len(hit) == 0:
                min_d = None
                n_cnt = 0
                contact_frac = 0.0
                # Indirect conformational coupling only if mutation is adjacent to active contacts
                ddg_proxy = 0.15 if m["resseq"] in (95, 96) and pid in ("7RPZ", "7T47") else 0.05
            else:
                r = hit.iloc[0]
                min_d = float(r["min_dist_A"])
                n_cnt = int(r["n_heavy_contacts_4p5A"])
                contact_frac = n_cnt / total_contacts
                # Physics-inspired empirical ddG impact proxy (kcal/mol):
                # proportional to contact density, closeness (<3.5 A), and electrostatic/hydrophobic mismatch
                closeness = max(0.2, (4.8 - min_d) / 1.8)
                phys_shift = 0.65 * abs(m["delta_charge"]) + 0.28 * abs(m["delta_hydro"])
                ddg_proxy = min(4.8, (0.35 + contact_frac * 9.5) * closeness * (0.7 + phys_shift))

            # Convert ddG proxy (kcal/mol at 310 K, RT=0.616) into fold-loss in Kd/IC50 estimate
            fold_loss = math.exp(ddg_proxy / 0.616)
            if ddg_proxy >= 1.8:
                severity = "Severe Resistance (>18x loss)"
            elif ddg_proxy >= 0.85:
                severity = "Moderate Resistance (4-18x loss)"
            elif ddg_proxy >= 0.30:
                severity = "Mild Impact (1.6-4x)"
            else:
                severity = "Spared / Bypasses Mutation"

            rows.append({
                "pdb_id": pid,
                "pocket_type": s["pocket_type"],
                "ligand_id": s["ligand_id"],
                "mutation": m["mut"],
                "resseq": m["resseq"],
                "min_dist_A": min_d,
                "contacts_4p5A": n_cnt,
                "contact_share_pct": round(contact_frac * 100, 1),
                "est_ddG_kcal_mol": round(ddg_proxy, 2),
                "est_fold_Kd_loss": round(min(999.0, fold_loss), 1),
                "vulnerability_class": severity,
                "mechanism": m["mechanism"],
            })
    return pd.DataFrame(rows)


def main():
    print("=== [01] Structural & Binding-Pocket Analysis (RCSB PDB) ===")
    summaries = []
    all_contacts = []
    exit_vectors = []

    for spec in STRUCTURES:
        print(f"  Analyzing {spec['pdb_id']} ({spec['label']})...")
        summary, contacts, ev = analyze_structure(spec)
        summaries.append(summary)
        all_contacts.extend(contacts)
        exit_vectors.extend(ev)
        print(
            f"    -> Ligand={summary['ligand_id']} ({summary['ligand_heavy_atoms']} heavy atoms), "
            f"KRAS chain={summary['kras_chain']} (pos12={summary['residue_12']}), "
            f"Contacts={summary['contacting_kras_residues']} res / {summary['total_kras_ligand_contacts_4p5A']} atom pairs, "
            f"Asp12 min={summary['asp12_min_dist_A']} A"
        )

    res_df = compute_resistance_matrix(all_contacts, summaries)
    ev_df = pd.DataFrame(exit_vectors).sort_values("exit_vector_score", ascending=False)

    (DATA_DIR / "structural_summary.json").write_text(json.dumps(summaries, indent=2), encoding="utf-8")
    pd.DataFrame(all_contacts).to_csv(DATA_DIR / "pocket_contacts.csv", index=False)
    res_df.to_csv(DATA_DIR / "resistance_vulnerability_matrix.csv", index=False)
    ev_df.to_csv(DATA_DIR / "protac_exit_vectors_7rpz.csv", index=False)

    print(f"  Saved structural_summary.json, pocket_contacts.csv ({len(all_contacts)} rows), "
          f"resistance_vulnerability_matrix.csv ({len(res_df)} rows), "
          f"protac_exit_vectors_7rpz.csv ({len(ev_df)} rows).")


if __name__ == "__main__":
    main()
