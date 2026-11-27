"""
05_generate_figures_and_reports.py
----------------------------------
Reads all computed datasets in data/ and generates:
  - 5 honest, publication-grade vector SVG figures in figures/
  - reports/REPORT_TR.md (Cited, Humble Turkish Computational Hypothesis-Prioritization Draft)
  - reports/REPORT_EN.md (Cited, Humble English Computational Hypothesis-Prioritization Draft)
  - README.md (Transparent bilingual repository landing page)
"""

from __future__ import annotations

import html
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"
REP_DIR = ROOT / "reports"
FIG_DIR.mkdir(exist_ok=True)
REP_DIR.mkdir(exist_ok=True)

FONT_SANS = "Inter, -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif"
FONT_MONO = "'JetBrains Mono', ui-monospace, SFMono-Regular, Consolas, monospace"


def esc(text: object) -> str:
    return html.escape(str(text), quote=True)


def svg_header(w: int, h: int, title: str) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" aria-label="{esc(title)}">',
        f'  <title>{esc(title)}</title>',
        '  <defs>',
        '    <style>',
        f'      .t-title {{ font: 700 16.5px {FONT_SANS}; fill: #0F172A; }}',
        f'      .t-sub {{ font: 400 11px {FONT_SANS}; fill: #475569; }}',
        f'      .t-sec {{ font: 700 12.5px {FONT_SANS}; fill: #1E293B; }}',
        f'      .t-lbl {{ font: 500 10.5px {FONT_SANS}; fill: #334155; }}',
        f'      .t-sm {{ font: 500 9.6px {FONT_SANS}; fill: #475569; }}',
        f'      .t-mono {{ font: 600 10.2px {FONT_MONO}; fill: #0F172A; }}',
        f'      .t-ax {{ font: 600 11px {FONT_SANS}; fill: #334155; }}',
        '    </style>',
        '  </defs>',
        f'  <rect x="0" y="0" width="{w}" height="{h}" rx="12" fill="#FFFFFF" stroke="#E2E8F0" stroke-width="1.5"/>',
    ]


# =============================================================================
# FIGURE 1: Measured Crystallographic Contact Matrix (6 PDBs, Verified Alleles)
# =============================================================================
def build_fig1(contact_mat: pd.DataFrame, contacts_df: pd.DataFrame) -> None:
    w, h = 1140, 540
    s = svg_header(w, h, "Measured Crystallographic Heavy-Atom Contacts Across 6 KRAS Structures")
    s.append('  <text x="28" y="34" class="t-title">Fig 1. Directly Measured Crystallographic Contacts (≤4.5 Å) Across 6 Verified KRAS Structures</text>')
    s.append('  <text x="28" y="53" class="t-sub">Pure geometric contact counts &amp; min Å distances from RCSB PDB (no heuristic ΔΔG fabrication). Alleles verified at Pos 12; allosteric effects not modeled.</text>')

    pdbs = ["7RPZ", "7T47", "8QVU", "8QU8", "6GJ8", "8TBK"]
    pdb_labels = {
        "7RPZ": "7RPZ [G12D] · Switch-II OFF (MRTX1133)",
        "7T47": "7T47 [G12D] · Switch-II ON (MRTX1133)",
        "8QVU": "8QVU [G12D] · VHL PROTAC (ACBI3 2.24Å)",
        "8QU8": "8QU8 [G12V Ref] · Cul2 Cryo-EM (ACBI3)",
        "6GJ8": "6GJ8 [G12D] · Switch-I/II Groove (BI-2852)",
        "8TBK": "8TBK [G12C Proxy] · CypA Glue (RMC-7977)",
    }
    sites = ["Y96D", "H95D/Q", "R68S", "Q99L", "D12V", "Y64"]

    lx, ly = 262, 104
    cw, ch = 62, 50

    s.append('  <text x="28" y="84" class="t-sec">A. Measured Heavy-Atom Contacts (≤4.5 Å) &amp; Min Distance (Å)</text>')
    for j, site in enumerate(sites):
        cx = lx + j * cw + cw / 2
        s.append(f'  <text x="{cx:.1f}" y="{ly - 10}" text-anchor="middle" class="t-mono">{esc(site)}</text>')

    def cell_style(cnt: int, min_d: float | None) -> tuple[str, str]:
        if cnt == 0 or min_d is None:
            return "#F1F5F9", "#64748B"
        if cnt >= 25 or min_d <= 3.0:
            return "#B91C1C", "#FFFFFF"
        if cnt >= 12:
            return "#EA580C", "#FFFFFF"
        return "#FDE68A", "#78350F"

    for i, pid in enumerate(pdbs):
        ry = ly + i * ch
        s.append(f'  <text x="{lx - 10}" y="{ry + ch/2 + 4:.1f}" text-anchor="end" class="t-lbl">{esc(pdb_labels[pid])}</text>')
        for j, site in enumerate(sites):
            row = contact_mat[(contact_mat["pdb_id"] == pid) & (contact_mat["site_label"] == site)]
            cnt = int(row["contacts_4p5A"].iloc[0]) if len(row) else 0
            md_val = row["min_dist_A"].iloc[0] if len(row) else np.nan
            min_d = None if pd.isna(md_val) else float(md_val)
            bg, fg = cell_style(cnt, min_d)
            rx = lx + j * cw
            s.append(f'  <rect x="{rx + 2}" y="{ry + 2}" width="{cw - 4}" height="{ch - 4}" rx="6" fill="{bg}" stroke="#FFFFFF" stroke-width="1"/>')
            top_txt = f"{cnt} cnt" if cnt > 0 else "0"
            bot_txt = f"{min_d:.2f} Å" if min_d is not None else ">4.5 Å"
            s.append(f'  <text x="{rx + cw/2:.1f}" y="{ry + 21}" text-anchor="middle" font-family="{FONT_MONO}" font-size="10.2" font-weight="700" fill="{fg}">{top_txt}</text>')
            s.append(f'  <text x="{rx + cw/2:.1f}" y="{ry + 36}" text-anchor="middle" font-family="{FONT_MONO}" font-size="9" fill="{fg}" opacity="0.92">{bot_txt}</text>')

    leg_y = ly + len(pdbs) * ch + 24
    cur_x = 28
    for col, txt in [
        ("#B91C1C", "Dense Contact (≥25 pairs or ≤3.0 Å)"),
        ("#EA580C", "Moderate Contact (12–24 pairs)"),
        ("#FDE68A", "Light Contact (1–11 pairs)"),
        ("#F1F5F9", "No Direct Contact (>4.5 Å)"),
    ]:
        s.append(f'  <rect x="{cur_x}" y="{leg_y - 10}" width="13" height="13" rx="3" fill="{col}" stroke="#CBD5E1"/>')
        s.append(f'  <text x="{cur_x + 18}" y="{leg_y + 1}" class="t-sm">{esc(txt)}</text>')
        cur_x += 178 if "Dense" in txt else (152 if "Moderate" in txt else 138)

    s.append(f'  <rect x="28" y="{leg_y + 18}" width="606" height="58" rx="8" fill="#FFFBEB" stroke="#FCD34D"/>')
    s.append(f'  <text x="40" y="{leg_y + 36}" class="t-lbl" fill="#92400E">Caveat: "0 direct contacts" is a steric observation ONLY — not proof of resistance immunity.</text>')
    s.append(f'  <text x="40" y="{leg_y + 52}" class="t-sm" fill="#92400E">Allosteric shifts can still disrupt binding, and 8TBK relies heavily on Y64 (40 contacts, 33.9% share)</text>')
    s.append(f'  <text x="40" y="{leg_y + 66}" class="t-sm" fill="#92400E">plus CypA (PPIA) contacts. 8QVU confirms true G12D+ACBI3 still packs against Y96 (32) &amp; H95 (24).</text>')

    # Right panel: Top residue contacts across 3 orthogonal G12D/Proxy pockets
    rx0, ry0 = 668, 104
    s.append(f'  <text x="{rx0}" y="84" class="t-sec">B. Top Experimental Anchor Residues (≤4.5 Å)</text>')
    groups = [
        ("7RPZ", "7RPZ [G12D] · Switch-II (MRTX1133)", "#0F766E"),
        ("8QVU", "8QVU [G12D] · VHL PROTAC (ACBI3)", "#7C3AED"),
        ("6GJ8", "6GJ8 [G12D] · Switch-I/II Groove (BI-2852)", "#2563EB"),
        ("8TBK", "8TBK [G12C Proxy] · CypA Glue (RMC-7977)", "#BE123C"),
    ]
    cur_y = ry0
    max_bar = 215
    max_cnt = 56.0
    for pid, glbl, color in groups:
        sub = contacts_df[contacts_df["pdb_id"] == pid].sort_values("n_heavy_contacts_4p5A", ascending=False).head(3)
        s.append(f'  <text x="{rx0}" y="{cur_y + 10}" font-family="{FONT_SANS}" font-size="10.8" font-weight="700" fill="{color}">{esc(glbl)}</text>')
        cur_y += 16
        for _, r in sub.iterrows():
            res_lbl = f"{r['resname']}{int(r['resseq'])}"
            cnt = int(r["n_heavy_contacts_4p5A"])
            md = float(r["min_dist_A"])
            bw = min(max_bar, (cnt / max_cnt) * max_bar)
            s.append(f'  <text x="{rx0 + 60}" y="{cur_y + 12}" text-anchor="end" class="t-mono">{res_lbl}</text>')
            s.append(f'  <rect x="{rx0 + 68}" y="{cur_y + 2}" width="{bw:.1f}" height="14" rx="3" fill="{color}" opacity="0.86"/>')
            s.append(f'  <text x="{rx0 + 74 + bw:.1f}" y="{cur_y + 12}" class="t-sm">{cnt} pairs ({md:.2f} Å)</text>')
            cur_y += 21
        cur_y += 14

    s.append('</svg>')
    (FIG_DIR / "fig1_pocket_contacts_and_resistance.svg").write_text("\n".join(s), encoding="utf-8")


# =============================================================================
# FIGURE 2: MRTX1133 Solvent Exposure (7RPZ) + True G12D VHL Lysines (8QVU)
# =============================================================================
def build_fig2(ev_df: pd.DataFrame, summaries: list[dict]) -> None:
    w, h = 1140, 490
    s = svg_header(w, h, "MRTX1133 Geometric Solvent Exposure (7RPZ) and True G12D VHL Lysines (8QVU)")
    s.append('  <text x="28" y="34" class="t-title">Fig 2. PROTAC Geometric Analysis: MRTX1133 Exposure (7RPZ [G12D]) &amp; VHL Lysine Reach (8QVU [G12D])</text>')
    s.append('  <text x="28" y="53" class="t-sub">Left: PCA 2D projection of MRTX1133 heavy atoms (PDB 7RPZ) colored by geometric solvent exposure. Right: KRAS G12D surface lysines near pVHL:EloC:EloB (PDB 8QVU, 2.24 Å).</text>')

    s.append('  <text x="28" y="84" class="t-sec">A. MRTX1133 (6IC) Heavy-Atom Geometric Crowding Map (PDB 7RPZ · G12D)</text>')
    px, py, pw, ph = 28, 96, 565, 362
    s.append(f'  <rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="10" fill="#0F172A" stroke="#1E293B"/>')

    coords = ev_df[["x", "y", "z"]].to_numpy(dtype=float)
    centered = coords - coords.mean(axis=0)
    _, _, vt = np.linalg.svd(centered, full_matrices=False)
    proj = centered @ vt[:2].T

    min_x, max_x = proj[:, 0].min(), proj[:, 0].max()
    min_y, max_y = proj[:, 1].min(), proj[:, 1].max()
    pad = 48
    sx_map = lambda v: px + pad + ((v - min_x) / max(1e-6, max_x - min_x)) * (pw - 2 * pad)
    sy_map = lambda v: py + ph - pad - ((v - min_y) / max(1e-6, max_y - min_y)) * (ph - 2 * pad)
    pts = [(sx_map(proj[i, 0]), sy_map(proj[i, 1])) for i in range(len(ev_df))]

    for i in range(len(coords)):
        for j in range(i + 1, len(coords)):
            if float(np.linalg.norm(coords[i] - coords[j])) <= 1.88:
                s.append(f'  <line x1="{pts[i][0]:.1f}" y1="{pts[i][1]:.1f}" x2="{pts[j][0]:.1f}" y2="{pts[j][1]:.1f}" stroke="#64748B" stroke-width="2.2" opacity="0.75"/>')

    def ev_color(score: float) -> str:
        if score >= 60:
            return "#10B981"
        if score >= 35:
            return "#38BDF8"
        if score >= 15:
            return "#F59E0B"
        return "#EF4444"

    records = ev_df.reset_index(drop=True)
    highlight_atoms = {"C29", "C30", "C31", "N06", "N05", "O02", "F23"}
    for i, r in records.iterrows():
        x2, y2 = pts[i]
        sc = float(r["geometric_exposure_index"])
        col = ev_color(sc)
        rad = 8.5 if sc >= 60 else (6.5 if r["atom_name"] in highlight_atoms else 5.2)
        if sc >= 60:
            s.append(f'  <circle cx="{x2:.1f}" cy="{y2:.1f}" r="14" fill="{col}" opacity="0.22"/>')
        s.append(f'  <circle cx="{x2:.1f}" cy="{y2:.1f}" r="{rad:.1f}" fill="{col}" stroke="#0F172A" stroke-width="1.3"/>')
        if r["atom_name"] in highlight_atoms:
            tag = f"{r['atom_name']} ({sc:.0f})"
            if r["atom_name"] == "N05":
                tag = "N05 · Asp12 (2.70Å)"
            elif r["atom_name"] == "O02":
                tag = "O02 · Buried (0)"
            dy = -13 if r["atom_name"] not in ("C30", "N06") else 17
            dx = 8 if r["atom_name"] == "C30" else 0
            s.append(f'  <text x="{x2 + dx:.1f}" y="{y2 + dy:.1f}" text-anchor="middle" font-family="{FONT_MONO}" font-size="9.4" font-weight="700" fill="#F8FAFC">{esc(tag)}</text>')

    s.append(f'  <circle cx="{px + 20}" cy="{py + ph - 16}" r="5" fill="#10B981"/><text x="{px + 30}" y="{py + ph - 13}" font-family="{FONT_SANS}" font-size="9.8" fill="#E2E8F0">Solvent-Exposed (≥60)</text>')
    s.append(f'  <circle cx="{px + 168}" cy="{py + ph - 16}" r="5" fill="#38BDF8"/><text x="{px + 178}" y="{py + ph - 13}" font-family="{FONT_SANS}" font-size="9.8" fill="#E2E8F0">Moderate (35–59)</text>')
    s.append(f'  <circle cx="{px + 296}" cy="{py + ph - 16}" r="5" fill="#F59E0B"/><text x="{px + 306}" y="{py + ph - 13}" font-family="{FONT_SANS}" font-size="9.8" fill="#E2E8F0">Pocket Rim (15–34)</text>')
    s.append(f'  <circle cx="{px + 428}" cy="{py + ph - 16}" r="5" fill="#EF4444"/><text x="{px + 438}" y="{py + ph - 13}" font-family="{FONT_SANS}" font-size="9.8" fill="#E2E8F0">Buried Core (&lt;15)</text>')

    # Right panel: True G12D crystal 8QVU lysine distances to VHL:EloC:EloB
    rx = 622
    s.append(f'  <text x="{rx}" y="84" class="t-sec">B. KRAS G12D Surface Lysines Near pVHL:EloC:EloB (PDB 8QVU)</text>')
    sum_8qvu = next(x for x in summaries if x["pdb_id"] == "8QVU")
    lys_list = sorted(sum_8qvu["kras_lysines_near_partner"], key=lambda x: x["min_dist_to_partner_A"])

    by = 106
    max_d = 24.0
    bw_max = 310
    for item in lys_list:
        kres = f"LYS{item['lys_resseq']}"
        dist = float(item["min_dist_to_partner_A"])
        bw = (dist / max_d) * bw_max
        col = "#0D9488" if dist <= 11.0 else ("#2563EB" if dist <= 17.0 else "#94A3B8")
        s.append(f'  <text x="{rx + 56}" y="{by + 14}" text-anchor="end" class="t-mono">{kres}</text>')
        s.append(f'  <rect x="{rx + 64}" y="{by + 2}" width="{bw:.1f}" height="17" rx="4" fill="{col}" opacity="0.88"/>')
        tag = "Closest E3 Interface" if dist <= 11.0 else ("Intermediate" if dist <= 17.0 else "Distal")
        s.append(f'  <text x="{rx + 72 + bw:.1f}" y="{by + 14}" class="t-sm">{dist:.2f} Å ({tag})</text>')
        by += 26

    cy = by + 18
    s.append(f'  <rect x="{rx}" y="{cy}" width="490" height="168" rx="10" fill="#F8FAFC" stroke="#CBD5E1"/>')
    s.append(f'  <text x="{rx + 16}" y="{cy + 24}" class="t-sec">Top Solvent-Exposed MRTX1133 Atoms (PDB 7RPZ · G12D)</text>')
    s.append(f'  <text x="{rx + 16}" y="{cy + 46}" class="t-mono" fill="#475569">Atom   Elem   Prot&lt;6Å   Radial(Å)   MinProt(Å)   Exposure</text>')
    s.append(f'  <line x1="{rx + 14}" y1="{cy + 53}" x2="{rx + 474}" y2="{cy + 53}" stroke="#E2E8F0"/>')
    ty = cy + 72
    for _, r in records.head(4).iterrows():
        line_txt = (
            f"{r['atom_name']:<6s} {r['element']:<6s} {int(r['protein_atoms_within_6A']):<9d} "
            f"{float(r['radial_dist_from_core_A']):<11.2f} {float(r['min_protein_dist_A']):<12.2f} {float(r['geometric_exposure_index']):.1f}/100"
        )
        s.append(f'  <text x="{rx + 16}" y="{ty}" class="t-mono" fill="#0F766E">{esc(line_txt)}</text>')
        ty += 20
    s.append(f'  <text x="{rx + 16}" y="{cy + 158}" class="t-sm">Note: 8QVU is true KRAS G12D+ACBI3 (2.24 Å); 8QU8 (G12V cryo-EM) used only for full Cul2 arm.</text>')

    s.append('</svg>')
    (FIG_DIR / "fig2_protac_exit_vectors.svg").write_text("\n".join(s), encoding="utf-8")


# =============================================================================
# FIGURE 3: Dual-Scope ClinicalTrials.gov (Narrow G12D vs Broad KRAS-PDAC)
# =============================================================================
def build_fig3(ws_df: pd.DataFrame) -> None:
    w, h = 1140, 560
    s = svg_header(w, h, "Dual-Scope ClinicalTrials.gov Query Audit (Narrow KRAS G12D vs Broad KRAS-PDAC)")
    s.append('  <text x="28" y="34" class="t-title">Fig 3. Dual-Scope ClinicalTrials.gov v2 &amp; PubMed Query Audit Across 16 KRAS–PDAC Topics</text>')
    s.append('  <text x="28" y="53" class="t-sub">Compares narrow explicit "KRAS G12D" trials against broader "KRAS + pancreatic" trials to prevent keyword-search blind spots (screening heuristic only).</text>')

    lx = 390
    pw = 530
    py = 96
    row_h = 26
    max_trials = 65.0
    map_w = lambda n: (min(max_trials, n) / max_trials) * pw

    s.append(f'  <rect x="{lx}" y="{py - 10}" width="{pw}" height="{len(ws_df) * row_h + 14}" rx="6" fill="#F8FAFC" stroke="#E2E8F0"/>')
    for xt in [0, 10, 20, 30, 40, 50, 60]:
        gx = lx + map_w(xt)
        s.append(f'  <line x1="{gx:.1f}" y1="{py - 10}" x2="{gx:.1f}" y2="{py + len(ws_df) * row_h + 4}" stroke="#E2E8F0" stroke-dasharray="3,3"/>')
        s.append(f'  <text x="{gx:.1f}" y="{py + len(ws_df) * row_h + 20}" text-anchor="middle" class="t-mono">{xt}</text>')

    s.append(f'  <text x="{lx + pw/2:.1f}" y="{py + len(ws_df) * row_h + 40}" text-anchor="middle" class="t-ax">Registered ClinicalTrials.gov Studies (Narrow "KRAS G12D" vs. Broader "KRAS + Pancreatic")</text>')
    s.append(f'  <text x="945" y="{py - 14}" class="t-mono" fill="#475569">PubMed   G12D   Broad</text>')

    for idx, (_, r) in enumerate(ws_df.iterrows()):
        cy = py + idx * row_h + 10
        if idx % 2 == 1:
            s.append(f'  <rect x="20" y="{cy - 12}" width="{w - 40}" height="{row_h}" fill="#F8FAFC" opacity="0.55"/>')

        short_t = str(r["topic_en"])
        if len(short_t) > 48:
            short_t = short_t[:47] + "…"
        s.append(f'  <text x="26" y="{cy + 4}" class="t-mono" fill="#0F766E">{r["topic_id"]}</text>')
        s.append(f'  <text x="64" y="{cy + 4}" class="t-sm">{esc(short_t)}</text>')

        n_nar = int(r["narrow_g12d_trials"])
        n_brd = int(r["broad_kras_pdac_trials"])
        n_pm = int(r["epmc_papers"])

        # Broader bar (slate-blue, bottom half)
        if n_brd > 0:
            s.append(f'  <rect x="{lx}" y="{cy + 1}" width="{max(3.0, map_w(n_brd)):.1f}" height="8" rx="2" fill="#93C5FD"/>')
        # Narrow G12D bar (crimson/teal, top half)
        if n_nar > 0:
            s.append(f'  <rect x="{lx}" y="{cy - 8}" width="{max(3.0, map_w(n_nar)):.1f}" height="8" rx="2" fill="#DC2626"/>')

        s.append(f'  <text x="970" y="{cy + 4}" text-anchor="end" class="t-mono">{n_pm}</text>')
        nar_col = "#059669" if n_nar == 0 else "#DC2626"
        s.append(f'  <text x="1032" y="{cy + 4}" text-anchor="end" class="t-mono" fill="{nar_col}">{n_nar}</text>')
        s.append(f'  <text x="1098" y="{cy + 4}" text-anchor="end" class="t-mono" fill="#1D4ED8">{n_brd}</text>')

    # Legend top
    s.append(f'  <rect x="{lx}" y="{py - 26}" width="12" height="8" rx="2" fill="#DC2626"/><text x="{lx + 17}" y="{py - 19}" class="t-sm">Narrow "KRAS G12D" Trials</text>')
    s.append(f'  <rect x="{lx + 185}" y="{py - 26}" width="12" height="8" rx="2" fill="#93C5FD"/><text x="{lx + 202}" y="{py - 19}" class="t-sm">Broader "KRAS + Pancreatic" Trials</text>')

    s.append('</svg>')
    (FIG_DIR / "fig3_whitespace_landscape.svg").write_text("\n".join(s), encoding="utf-8")


# =============================================================================
# FIGURE 4: Real PubChem ADMET & Oral/bRo5 Physicochemical Space
# =============================================================================
def build_fig4(admet_df: pd.DataFrame) -> None:
    w, h = 1140, 505
    s = svg_header(w, h, "Live PubChem Physicochemical Space Across 19 KRAS G12D Candidates")
    s.append('  <text x="28" y="34" class="t-title">Fig 4. Live PubChem Physicochemical &amp; Delivery Space (MW vs. TPSA Across 19 Candidates)</text>')
    s.append('  <text x="28" y="53" class="t-sub">18 of 19 compounds fetched live from NIH PubChem PUG-REST. Shaded boxes show Oral Ro5/Veber vs. bRo5 (PROTAC/Macrocycle) bounds.</text>')

    px, py, pw, ph = 86, 84, 740, 355
    max_mw, max_tpsa = 1720.0, 350.0
    map_x = lambda mw: px + (min(max_mw, mw) / max_mw) * pw
    map_y = lambda tpsa: py + ph - (min(max_tpsa, tpsa) / max_tpsa) * ph

    s.append(f'  <rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="6" fill="#F8FAFC" stroke="#CBD5E1"/>')
    bx2, by1 = map_x(1150), map_y(230)
    s.append(f'  <rect x="{px + 1}" y="{by1:.1f}" width="{bx2 - px - 1:.1f}" height="{py + ph - by1 - 1:.1f}" fill="#EFF6FF" stroke="#93C5FD" stroke-dasharray="4,3"/>')
    s.append(f'  <text x="{bx2 - 8:.1f}" y="{by1 + 15:.1f}" text-anchor="end" font-family="{FONT_SANS}" font-size="10" font-weight="700" fill="#1D4ED8">bRo5 Zone (MW≤1150, TPSA≤230)</text>')

    rx2, ry1 = map_x(500), map_y(140)
    s.append(f'  <rect x="{px + 1}" y="{ry1:.1f}" width="{rx2 - px - 1:.1f}" height="{py + ph - ry1 - 1:.1f}" fill="#ECFDF5" stroke="#6EE7B7" stroke-width="1.5"/>')
    s.append(f'  <text x="{rx2 - 6:.1f}" y="{ry1 + 14:.1f}" text-anchor="end" font-family="{FONT_SANS}" font-size="10" font-weight="700" fill="#047857">Oral Ro5/Veber</text>')

    for xt in [200, 400, 600, 800, 1000, 1200, 1400, 1600]:
        gx = map_x(xt)
        s.append(f'  <line x1="{gx:.1f}" y1="{py}" x2="{gx:.1f}" y2="{py + ph}" stroke="#E2E8F0" stroke-dasharray="2,3"/>')
        s.append(f'  <text x="{gx:.1f}" y="{py + ph + 18}" text-anchor="middle" class="t-mono">{xt}</text>')
    for yt in [0, 50, 100, 150, 200, 250, 300, 350]:
        gy = map_y(yt)
        s.append(f'  <line x1="{px}" y1="{gy:.1f}" x2="{px + pw}" y2="{gy:.1f}" stroke="#E2E8F0" stroke-dasharray="2,3"/>')
        s.append(f'  <text x="{px - 10}" y="{gy + 4:.1f}" text-anchor="end" class="t-mono">{yt}</text>')

    s.append(f'  <text x="{px + pw/2:.1f}" y="{py + ph + 40}" text-anchor="middle" class="t-ax">Molecular Weight — MW (Da)</text>')
    s.append(f'  <text x="26" y="{py + ph/2:.1f}" text-anchor="middle" transform="rotate(-90 26 {py + ph/2:.1f})" class="t-ax">Topological Polar Surface Area — TPSA (Å²)</text>')

    def mod_color(m: str) -> str:
        if "PROTAC" in m:
            return "#7C3AED"
        if "Tri-Complex" in m:
            return "#DB2777"
        if "Macrocycle" in m or "Peptide" in m:
            return "#EA580C"
        if "Groove" in m:
            return "#0284C7"
        if "Direct" in m:
            return "#0F766E"
        return "#16A34A"

    label_offsets = {
        "MRTX1133": (8, -8), "HRS-4642": (8, 12), "BI-2852": (8, -6), "BI-2865": (8, -6),
        "Sotorasib (Ref G12C)": (-10, 14), "Adagrasib (Ref G12C)": (8, 4), "RMC-7977": (8, -6),
        "RMC-9805 (Zoldonrasib)": (8, 4), "ACBI3": (-8, -10), "ASP3082 (Setidegrasib)": (8, 4),
        "LUNA18": (-14, -10), "Inobrodib (CCS1477)": (8, 12), "Pelabresib (CPI-0610)": (-6, -9),
        "VT3989": (8, 10), "TNO155": (-8, -9), "Afatinib": (8, -8),
        "Hydroxychloroquine": (8, 4), "Sulfasalazine": (-8, 14),
    }

    for _, r in admet_df.iterrows():
        if pd.isna(r["mw"]) or pd.isna(r["tpsa"]):
            continue
        cx, cy = map_x(float(r["mw"])), map_y(float(r["tpsa"]))
        col = mod_color(str(r["modality"]))
        s.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="6.5" fill="{col}" fill-opacity="0.88" stroke="#FFFFFF" stroke-width="1.5"/>')
        nm = str(r["name"])
        if nm in label_offsets:
            dx, dy = label_offsets[nm]
            anchor = "end" if dx < 0 else "start"
            short = nm.replace(" (Ref G12C)", "").replace(" (CCS1477)", "").replace(" (CPI-0610)", "").replace(" (Zoldonrasib)", "").replace(" (Setidegrasib)", "")
            s.append(f'  <text x="{cx + dx:.1f}" y="{cy + dy:.1f}" text-anchor="{anchor}" class="t-sm" font-weight="600">{esc(short)}</text>')

    rx = 852
    s.append(f'  <text x="{rx}" y="102" class="t-sec">Modality Legend</text>')
    my = 126
    for ml, mc in [
        ("Direct Switch-II Small Mol", "#0F766E"),
        ("Switch-I/II Probe (BI-2852)", "#0284C7"),
        ("Tri-Complex Molecular Glue", "#DB2777"),
        ("PROTAC Degrader", "#7C3AED"),
        ("Macrocyclic Peptide", "#EA580C"),
        ("Combo / Repurposing Partner", "#16A34A"),
    ]:
        s.append(f'  <circle cx="{rx + 7}" cy="{my - 4}" r="5.5" fill="{mc}"/>')
        s.append(f'  <text x="{rx + 20}" y="{my}" class="t-lbl">{esc(ml)}</text>')
        my += 23

    s.append(f'  <rect x="{rx}" y="276" width="264" height="164" rx="10" fill="#FFFBEB" stroke="#FCD34D"/>')
    s.append(f'  <text x="{rx + 12}" y="298" class="t-sec" fill="#92400E">Key Caveats (PMID-Verified)</text>')
    ny = 318
    for ln in [
        "• BI-2852: Ro5-like, BUT weak cellular",
        "  potency (~6–10 µM) & non-functional",
        "  dimer artifact (PMID 32047043).",
        "• HCQ: Good oral PK, BUT negative OS",
        "  in metastatic PDAC RCT (PMID 31120501).",
        "• Sulfasalazine: Colonic azo-cleavage",
        "  limits systemic tumor exposure.",
        "• PROTACs / LUNA18: MW > 1000 Da (bRo5).",
    ]:
        s.append(f'  <text x="{rx + 12}" y="{ny}" class="t-sm" fill="#78350F">{esc(ln)}</text>')
        ny += 14.8

    s.append('</svg>')
    (FIG_DIR / "fig4_candidate_admet_space.svg").write_text("\n".join(s), encoding="utf-8")


# =============================================================================
# FIGURE 5: Transparent Heuristic Rubric Priority & Weight Sensitivity (NOT %)
# =============================================================================
def build_fig5(rubric_df: pd.DataFrame) -> None:
    w, h = 1140, 560
    s = svg_header(w, h, "Heuristic Multi-Criteria Hypothesis Prioritization & Weight Sensitivity (0-100)")
    s.append('  <text x="28" y="34" class="t-title">Fig 5. Heuristic Hypothesis Prioritization Rubric &amp; Weight Sensitivity (N = 10,000 Dirichlet Perturbations)</text>')
    s.append('  <text x="28" y="53" class="t-sub" fill="#B91C1C">DISCLAIMER: Assumption-based 0–100 ranking rubric ONLY — NOT measured clinical success probabilities (historical oncology Phase I→Approval ~3.4–5.3%, PMID 29394327).</text>')

    lx = 425
    pw = 490
    py = 96
    row_h = 41
    map_x = lambda sc: lx + (sc / 100.0) * pw

    s.append(f'  <rect x="{lx}" y="{py - 12}" width="{pw}" height="{len(rubric_df) * row_h + 16}" rx="6" fill="#F8FAFC" stroke="#E2E8F0"/>')
    for sc in [0, 20, 40, 60, 80, 100]:
        gx = map_x(sc)
        s.append(f'  <line x1="{gx:.1f}" y1="{py - 12}" x2="{gx:.1f}" y2="{py + len(rubric_df) * row_h + 4}" stroke="#E2E8F0" stroke-dasharray="3,3"/>')
        s.append(f'  <text x="{gx:.1f}" y="{py + len(rubric_df) * row_h + 22}" text-anchor="middle" class="t-mono">{sc}</text>')

    s.append(f'  <text x="{lx + pw/2:.1f}" y="{py + len(rubric_df) * row_h + 42}" text-anchor="middle" class="t-ax">Heuristic Priority Rubric Score (0–100 · Bar = 5th–95th Weight-Sensitivity Spread)</text>')
    s.append(f'  <text x="938" y="{py - 18}" class="t-mono" fill="#475569">Score    G12D   Broad</text>')

    for idx, (_, r) in enumerate(rubric_df.iterrows()):
        cy = py + idx * row_h + 16
        if idx % 2 == 1:
            s.append(f'  <rect x="20" y="{cy - 18}" width="{w - 40}" height="{row_h}" fill="#F8FAFC" opacity="0.55"/>')

        short_t = str(r["title_en"])
        if len(short_t) > 52:
            short_t = short_t[:51] + "…"
        s.append(f'  <text x="26" y="{cy + 4}" class="t-mono" fill="#0F766E">{r["hypothesis_id"]}</text>')
        s.append(f'  <text x="58" y="{cy + 4}" class="t-lbl">{esc(short_t)}</text>')

        lo, hi = [float(v) for v in str(r["weight_sensitivity_ci90"]).split("-")]
        mean_sc = float(r["heuristic_priority_0_100"])
        col = "#0F766E" if mean_sc >= 76 else ("#2563EB" if mean_sc >= 68 else "#64748B")

        s.append(f'  <rect x="{lx}" y="{cy - 7}" width="{map_x(mean_sc) - lx:.1f}" height="14" rx="4" fill="{col}" opacity="0.22"/>')
        s.append(f'  <line x1="{map_x(lo):.1f}" y1="{cy}" x2="{map_x(hi):.1f}" y2="{cy}" stroke="{col}" stroke-width="3.4" stroke-linecap="round"/>')
        s.append(f'  <circle cx="{map_x(mean_sc):.1f}" cy="{cy}" r="5.5" fill="{col}" stroke="#FFFFFF" stroke-width="1.3"/>')

        s.append(f'  <text x="972" y="{cy + 4}" text-anchor="end" class="t-mono" fill="{col}">{mean_sc:.1f}</text>')
        s.append(f'  <text x="1032" y="{cy + 4}" text-anchor="end" class="t-mono">{int(r["narrow_g12d_trials"])}</text>')
        s.append(f'  <text x="1098" y="{cy + 4}" text-anchor="end" class="t-mono" fill="#1D4ED8">{int(r["broad_kras_pdac_trials"])}</text>')

    s.append('</svg>')
    (FIG_DIR / "fig5_hypothesis_probabilities.svg").write_text("\n".join(s), encoding="utf-8")


# =============================================================================
# REPORTS: REPORT_TR.md, REPORT_EN.md, README.md (Fully Cited & Honest)
# =============================================================================
def build_reports(
    summaries: list[dict],
    contact_mat: pd.DataFrame,
    ev_df: pd.DataFrame,
    clin_sum: dict,
    ws_df: pd.DataFrame,
    admet_df: pd.DataFrame,
    rubric_df: pd.DataFrame,
    roadmap: dict,
) -> None:
    by_id = {x["pdb_id"]: x for x in summaries}
    top_ev = ev_df.head(4)
    qvu_lys = sorted(by_id["8QVU"]["kras_lysines_near_partner"], key=lambda x: x["min_dist_to_partner_A"])
    qu8_lys = sorted(by_id["8QU8"]["kras_lysines_near_partner"], key=lambda x: x["min_dist_to_partner_A"])

    def fmt_contact_table() -> str:
        hdr = "| PDB | Doğrulanan Alel | Bağlanma Modu | Y96 | H95 | R68 | Q99 | Pos 12 | Y64 |"
        sep = "| :--- | :-: | :--- | :-: | :-: | :-: | :-: | :-: | :-: |"
        rows = [hdr, sep]
        for pid in ["7RPZ", "7T47", "8QVU", "8QU8", "6GJ8", "8TBK"]:
            info = by_id[pid]
            cells = []
            for site in ["Y96D", "H95D/Q", "R68S", "Q99L", "D12V", "Y64"]:
                r = contact_mat[(contact_mat["pdb_id"] == pid) & (contact_mat["site_label"] == site)].iloc[0]
                cnt = int(r["contacts_4p5A"])
                if cnt == 0:
                    cells.append("`0` (>4.5 Å)")
                else:
                    cells.append(f"**`{cnt}`** ({float(r['min_dist_A']):.2f} Å)")
            rows.append(f"| [`{pid}`](https://www.rcsb.org/structure/{pid}) | **{info['verified_allele']}** | {info['pocket_type']} | " + " | ".join(cells) + " |")
        return "\n".join(rows)

    def fmt_ws_table(lang: str) -> str:
        if lang == "tr":
            hdr = "| ID | Araştırma Kesişimi | PubMed | Dar `KRAS G12D` Çalışma | Geniş `KRAS+PDAC` Çalışma | Örnek NCT | Sorgu Seyreklik İndeksi |"
        else:
            hdr = "| ID | Research Intersection | PubMed | Narrow `KRAS G12D` Trials | Broad `KRAS+PDAC` Trials | Sample NCTs | Query-Sparsity Index |"
        sep = "| :-: | :--- | :-: | :-: | :-: | :--- | :-: |"
        rows = [hdr, sep]
        for _, r in ws_df.iterrows():
            topic = r["topic_tr"] if lang == "tr" else r["topic_en"]
            ncts = str(r["sample_g12d_ncts"]) if pd.notna(r["sample_g12d_ncts"]) and str(r["sample_g12d_ncts"]).strip() else (str(r["sample_broad_ncts"]) if pd.notna(r["sample_broad_ncts"]) else "—")
            rows.append(
                f"| `{r['topic_id']}` | {topic} | `{int(r['epmc_papers'])}` | `{int(r['narrow_g12d_trials'])}` | "
                f"**`{int(r['broad_kras_pdac_trials'])}`** | `{ncts}` | `{float(r['query_gap_heuristic']):.1f}` |"
            )
        return "\n".join(rows)

    def fmt_admet_table() -> str:
        hdr = "| Molekül | Modalite | PubChem CID | MW (Da) | XLogP | TPSA (Å²) | PK Sınıfı | Kaynak (PMID/NCT) |"
        sep = "| :--- | :--- | :-: | :-: | :-: | :-: | :--- | :--- |"
        rows = [hdr, sep]
        for _, r in admet_df.iterrows():
            cid = f"[{int(r['cid'])}](https://pubchem.ncbi.nlm.nih.gov/compound/{int(r['cid'])})" if pd.notna(r["cid"]) else "Lit."
            rows.append(
                f"| **{r['name']}** | {r['modality']} | {cid} | {float(r['mw']):.1f} | {float(r['xlogp']):.1f} | {float(r['tpsa']):.1f} | {r['pk_class']} | `{r['pmid_ref']}` |"
            )
        return "\n".join(rows)

    def fmt_rubric_table(lang: str) -> str:
        if lang == "tr":
            hdr = "| Sıra | ID | Hipotez | Rubrik Skoru (0–100 · Varsayım Bazlı)* | Ağırlık Duyarlılığı | Dar G12D / Geniş PDAC Çalışma | Kaynaklar (PMID/NCT) |"
        else:
            hdr = "| Rank | ID | Hypothesis | Rubric Score (0–100 · Assumption-Based)* | Weight Sensitivity | Narrow G12D / Broad PDAC Trials | Verified Refs (PMID/NCT) |"
        sep = "| :-: | :-: | :--- | :-: | :-: | :-: | :--- |"
        rows = [hdr, sep]
        for rank, (_, r) in enumerate(rubric_df.iterrows(), 1):
            t_col = r["title_tr"] if lang == "tr" else r["title_en"]
            rows.append(
                f"| {rank} | **{r['hypothesis_id']}** | {t_col} | **{float(r['heuristic_priority_0_100']):.1f}** | `[{r['weight_sensitivity_ci90']}]` | "
                f"`{int(r['narrow_g12d_trials'])}` / `{int(r['broad_kras_pdac_trials'])}` | `{r['key_pmids']}` |"
            )
        return "\n".join(rows)

    ev_bullets = "\n".join(
        f"- **`{r['atom_name']}`** ({r['element']}): 6 Å içinde `{int(r['protein_atoms_within_6A'])}` protein atomu, çekirdekten uzaklık `{float(r['radial_dist_from_core_A']):.2f} Å`, Geometrik Açıklık İndeksi `{float(r['geometric_exposure_index']):.1f}/100`"
        for _, r in top_ev.iterrows()
    )
    qvu_lys_str = ", ".join(f"**`LYS{x['lys_resseq']}`** (`{x['min_dist_to_partner_A']:.2f} Å`)" for x in qvu_lys[:5])
    qu8_lys_str = ", ".join(f"**`LYS{x['lys_resseq']}`** (`{x['min_dist_to_partner_A']:.2f} Å`)" for x in qu8_lys[:4])

    # -------------------------------------------------------------------------
    # REPORT_TR.md
    # -------------------------------------------------------------------------
    report_tr = f"""# Pankreas Kanseri (`PDAC`) — `KRAS G12D` Hesaplamalı Yapı Analizi ve Hipotez Önceliklendirme Taslağı

> ⚠️ **Zorunlu Bilimsel Uyarı ve Kapsam Sınırları:**  
> Bu belge yeni bir ilaç keşfi veya klinik etkinlik kanıtı **değildir**; açık erişimli veri tabanlarından (`RCSB PDB`, `ClinicalTrials.gov v2`, `NCBI PubMed`, `NIH PubChem`) derlenen gerçek ölçümlerle oluşturulmuş bir **hesaplamalı hipotez önceliklendirme taslağıdır**.  
> 1. **Temas verileri (`≤ 4.5 Å`)** gerçek kristal koordinatlarından ölçülmüştür; ancak *"doğrudan temas yok"* gözlemi **allosterik direnç veya cep-spesifik diğer mutasyonların (ör. `Y64`, `CypA`) olmayacağı anlamına gelmez.**  
> 2. **Önceliklendirme skorları (`0–100`)** varsayımlara dayalı, deneysel olarak doğrulanmamış bir sıralama rubriğidir — **gerçek klinik başarı olasılığı değildir.** Tarihsel onkoloji Faz I → FDA onay oranı genel olarak yalnızca **~%3.4–%5.3** düzeyindedir (*Wong et al., Biostatistics 2019, PMID `29394327`; Corrigendum PMID `30445524`*).  
> 3. **Klinik çalışma sayımları** anahtar kelime sorgularına dayanır; dahili bileşik kodlarıyla veya genel *"KRAS-mutant solid tümör"* etiketiyle kayıtlı çalışmalar dar sorgularda görünmeyebilir. Bu nedenle hem **dar (`KRAS G12D`)** hem de **geniş (`KRAS + pancreatic`)** sayımlar birlikte raporlanmıştır.

---

## 1. İncelenen 6 Deneysel PDB / Cryo-EM Yapısı (Alel Doğrulamalı)

Her yapının 12. amino asit pozisyonu doğrudan atomik koordinatlardan doğrulanmıştır (`scripts/01_structural_pocket_analysis.py`):

- **[`7RPZ`](https://www.rcsb.org/structure/7RPZ) (`1.30 Å`, X-ray — Doğrulanan Alel: `G12D`):** KRAS G12D (GDP/OFF) + **MRTX1133 (`6IC`)** (*Wang et al., J Med Chem 2022, PMID `34889605`*). `23` rezidü / `299` ağır-atom teması (`≤ 4.5 Å`); bisiklik piperazin azotu (`N05`) ile mutant `Asp12` arasında **`2.70 Å`** mesafede tuz köprüsü.
- **[`7T47`](https://www.rcsb.org/structure/7T47) (`1.27 Å`, X-ray — Doğrulanan Alel: `G12D`):** KRAS G12D (GppCp/ON) + **MRTX1133 (`6IC`)**. Aktif GTP-analoğu durumunda da `22` rezidü / `309` temas ve **`2.73 Å`** `Asp12` teması korunur.
- **[`8QVU`](https://www.rcsb.org/structure/8QVU) (`2.24 Å`, X-ray — Doğrulanan Alel: `G12D`):** **Gerçek KRAS G12D (`C118S`, GDP) + `ACBI3` PROTAC (`WYL`) + `pVHL:ElonginC:ElonginB`** kristal yapısı (*Popow et al., Science 2024, PMID `39298590`*). `16` KRAS rezidüsü / `245` temas + `74` E3 partner teması.
- **[`8QU8`](https://www.rcsb.org/structure/8QU8) (`3.50 Å`, Cryo-EM — Doğrulanan Alel: `G12V` Referans):** KRAS **`G12V`** (G12D **değildir!**) + `ACBI3` + tam `VHL/EloB/EloC/Cullin-2/Rbx1` kompleksi (*PMID `39298590`*). Yalnızca tam Cullin-2/Rbx1 kol geometrisini karşılaştırmak için referans olarak dahil edilmiştir.
- **[`6GJ8`](https://www.rcsb.org/structure/6GJ8) (`1.65 Å`, X-ray — Doğrulanan Alel: `G12D`):** KRAS G12D (GppCp/ON) + **`BI-2852` (`F0K`)** (*Kessler et al., PNAS 2019, PMID `31332011`*). Switch-I/II oluğuna (`GLU37 2.57 Å`, `SER39 2.71 Å`, `ASP54 2.75 Å`) bağlanır. **Önemli kısıt:** `BI-2852` biyokimyasal olarak ~750 nM olsa da hücresel etkinliği zayıftır (mikromolar aralık) ve kristal/çözeltide işlevsiz KRAS dimerleri indükler (*Tran et al., PNAS 2020, PMID `32047043`*).
- **[`8TBK`](https://www.rcsb.org/structure/8TBK) (`1.26 Å`, X-ray — Doğrulanan Alel: `G12C` Yapısal Vekil):** KRAS **`G12C`** (G12D **değildir!**) + **`RMC-7977` (`ZNI`)** + Siklofilin A (`CypA`) tri-kompleksi (*Holderfield et al., Nature 2024, PMID `38589574`*). Açık erişimli bir `G12D` CypA tri-kompleks PDB'si bulunmadığından efektör-yüzey temas geometrisi için yapısal vekil olarak kullanılmıştır.

---

## 2. Doğrudan Ölçülen Kristalografik Temas Matrisi (Heuristik ΔΔG Yoktur)

![Fig 1. Directly Measured Crystallographic Contacts Across 6 KRAS Structures](../figures/fig1_pocket_contacts_and_resistance.svg)

{fmt_contact_table()}

### Yapısal Temas Gözlemleri (Hipotezler ve Kısıtlar)
1. **Gerçek `G12D` PROTAC Kristali (`8QVU`) Switch-II Temaslarını Korur:** `ACBI3` (`8QVU`), `MRTX1133` (`7RPZ`/`7T47`) gibi Switch-II duvarındaki **`TYR96` (`32` temas, `3.40 Å`)**, **`HIS95` (`24` temas, `3.34 Å`)** ve **`TYR64` (`33` temas, `3.25 Å`)** rezidüleriyle yoğun doğrudan temas kurar. Bu nedenle `Y96D`/`H95Q` gibi Switch-II mutasyonlarının (*Dilly et al., Cancer Discov 2024, PMID `38975874`*) Switch-II tabanlı PROTAC'ları da etkileme riski deneysel olarak (SPR/HiBiT) test edilmelidir.
2. **`0` Doğrudan Temas = "Dirençten Muaf" Demek Değildir:** `6GJ8` ve `8TBK` yapılarında `Y96`, `H95`, `R68` ve `Q99` ile `≤ 4.5 Å` doğrudan temas ölçülmemiştir; ancak **`8TBK` toplam KRAS temaslarının %33.9'unu tek başına `TYR64` (`40` temas, `3.40 Å`) üzerinden** ve ayrıca Siklofilin A (`CypA` / `PPIA`) arayüzünden kurar. Allosterik konformasyon değişimleri veya kendi ceplerine özgü direnç mutasyonları saf geometrik temas sayımıyla dışlanamaz.

---

## 3. PROTAC Geometrik Analizi: `7RPZ` Solvent Açıklığı & `8QVU` (`G12D`) VHL Lizinleri

![Fig 2. MRTX1133 Solvent Exposure & True G12D VHL Lysines](../figures/fig2_protac_exit_vectors.svg)

- **`7RPZ` (`G12D`) üzerinde MRTX1133'ün en düşük sterik sıkışıklığa sahip (solvent-açık) atomları:**
{ev_bullets}
  *(Buna karşılık `N05` [Asp12 `2.70 Å`] ve gömülü `O02` [`41` protein atomu `< 6 Å`] çekirdek temasları için kritiktir.)*
- **Gerçek `G12D` VHL Kristalinde (`8QVU`) E3 Arayüzüne En Yakın KRAS Yüzey Lizinleri:** {qvu_lys_str}.  
  *(Karşılaştırma — `8QU8` [`G12V` tam Cullin-2 cryo-EM]: {qu8_lys_str}. Her iki yapıda da **`LYS101` (~8 Å)** VHL arayüzüne en yakın yüzey lizinidir.)*

---

## 4. Çift-Kapsamlı Klinik Çalışma (`ClinicalTrials.gov v2`) ve PubMed Sorgu Denetimi

Dar `"KRAS G12D"` sorgusu **`{clin_sum['total_kras_g12d_trials']}` çalışma** döndürdü (`{clin_sum['pdac_relevant_trials']}` PDAC/solid tümör). Anahtar kelime körlüğünü önlemek için her başlık ayrıca geniş `"KRAS + pancreatic"` sorgusuyla da ölçüldü:

![Fig 3. Dual-Scope ClinicalTrials.gov Query Audit](../figures/fig3_whitespace_landscape.svg)

{fmt_ws_table("tr")}

**Sorgu Yorumunda Önemli Düzeltmeler:**
- **Hidroksiklorokin (HCQ) / Otofaji Uyarısı (`WS06`):** Dar `"KRAS G12D"` sorgusunda `0` görünse de, pankreas kanserinde otofaji inhibisyonu için hidroksiklorokin randomize Faz II klinik çalışmalarda denenmiş ve metastatik PDAC'ta gemsitabin/nab-paklitaksel'e eklenmesinin **genel sağkalımı (OS) iyileştirmediği** gösterilmiştir (*Karasic et al., JAMA Oncol 2019, PMID `31120501`*; preoperatif çalışma: *Zeh et al., Clin Cancer Res 2020, PMID `32156749`*). Öte yandan `KRAS G12D` inhibisyonuna karşı `AGER`-bağımlı makropinositoz direnci bildirilmiştir (*Li et al., Sci Transl Med 2025, PMID `39879317`*); bu nedenle düz HCQ yerine seçici `ULK1/2` veya makropinositoz hedefleri incelenmelidir.
- **BET / Asetilasyon Direnci (`WS02`):** `MRTX1133` direncinin PDAC modellerinde **BET inhibisyonuna artan duyarlılıkla** ilişkili olduğu (*Principe et al., Mol Cancer Ther 2026, PMID `41527355`*) ve `HDAC5` kaybının `c-Myc` asetilasyonu üzerinden KRAS inhibisyon direncini tetiklediği (*Chen et al., J Clin Invest 2026, PMID `41379561`*) hakemli literatürde bildirilmiştir.

---

## 5. 4 Modalitede 19 Molekülün Canlı PubChem ADMET Profili ve Kısıtları

![Fig 4. Live PubChem Physicochemical Space](../figures/fig4_candidate_admet_space.svg)

{fmt_admet_table()}

---

## 6. Varsayımlara Dayalı Hipotez Önceliklendirme Rubriği (Gerçek Klinik Olasılık Değildir!)

Aşağıdaki skorlar (`0–100`), 5 açık rubrik kriterinin (`mekanistik kanıt`, `Switch-II ortogonalliği`, `PubChem PK/teslimat`, `ıslak-lab erişilebilirliği`, `sorgu seyrekliği`) ağırlıklı ortalaması ve `N = 10.000` Dirichlet ağırlık duyarlılığı aralığıdır. **Bunlar deneysel olarak doğrulanmamış, varsayımlara dayalı sıralama puanlarıdır — klinik başarı yüzdesi olarak okunmamalıdır.**

![Fig 5. Heuristic Hypothesis Prioritization Rubric & Weight Sensitivity](../figures/fig5_hypothesis_probabilities.svg)

{fmt_rubric_table("tr")}

### Öne Çıkan Kısıtlar ve Riskler (Her Hipotez İçin Açık Notlar)
- **`H1` (BET Kombinasyonu, `PMID 41527355`):** BET inhibitörlerinin trombositopeni/hematolojik toksisitesi nedeniyle aralıklı dozlama şemaları test edilmelidir.
- **`H2` (Tri-Kompleks + YAP/TEAD, `PMID 38589574`, `38975874`):** Tri-kompleks direnci Switch-I (`Y64`) veya `PPIA` (`CypA`) mutasyonlarıyla yine gelişebilir; TEAD inhibitörlerinde böbrek/proteinüri güvenliği izlenmelidir.
- **`H4` (Otofaji/Makropinositoz):** Metastatik PDAC'ta negatif sonuç veren HCQ+kemoterapi RCT'si (*PMID `31120501`*) nedeniyle düz HCQ yerine seçici `ULK1/2` veya makropinositoz inhibitörleri (`PMID 39879317`) önceliklendirilmiştir.
- **`H7` (Ferroptoz / Sulfasalazin, `PMID 32241947`):** Oral sulfasalazinin kalın bağırsakta hızlı azo-parçalanması nedeniyle PDAC tümör içi sistemik konsantrasyonu düşüktür; yalnızca *in-vitro* araç olarak görülmeli, *in-vivo* için sistemik `SLC7A11`/sisteinaz analogları gerekir.
- **`H8` (`BI-2852` Tabanlı Switch-I/II PROTAC — Yüksek Riskli Erken Kavram):** `BI-2852`'nin zayıf mikromolar hücresel etkinliği ve işlevsiz dimer artefaktı (*PMID `31332011`, `32047043`*) nedeniyle PROTAC linker tasarımından **önce** başlığın monomerik bağlanma afinitesi 20×+ iyileştirilmelidir.

---

## 7. 3 Kademeli Islak Laboratuvar (Wet-Lab) Doğrulama Taslağı

### Kademe 1 — Biyokimyasal & Biyofiziksel Doğrulama (`{roadmap['tier1_biochemical']['duration_weeks']} Hafta`)
""" + "\n".join(
        f"- **{a['assay']}** → *Go Kriteri:* `{a['go_criteria']}`" for a in roadmap["tier1_biochemical"]["assays"]
    ) + f"""

### Kademe 2 — PDAC Hücre Paneli, İzojenik Direnç & Sinerji (`{roadmap['tier2_cellular']['duration_weeks']} Hafta`)
""" + "\n".join(
        f"- **{a['assay']}** → *Go Kriteri:* `{a['go_criteria']}`" for a in roadmap["tier2_cellular"]["assays"]
    ) + f"""

### Kademe 3 — Hasta Kaynaklı Organoid (PDO) & Ortotopik KPC Modeli (`{roadmap['tier3_translational']['duration_weeks']} Hafta`)
""" + "\n".join(
        f"- **{a['assay']}** → *Go Kriteri:* `{a['go_criteria']}`" for a in roadmap["tier3_translational"]["assays"]
    ) + """

---

## 8. Doğrulanmış Kaynaklar (PMID & PDB)

1. Wang X. et al., *J Med Chem* 2022 — MRTX1133 (`PMID 34889605`; `PDB 7RPZ`, `7T47`).
2. Wei D. et al., *Clin Cancer Res* 2024 — MRTX1133 in PDAC (`PMID 37831007`).
3. Popow J. et al., *Science* 2024 — ACBI3 pan-KRAS VHL PROTAC (`PMID 39298590`; `PDB 8QVU` [G12D], `PDB 8QU8` [G12V]).
4. Kessler D. et al., *PNAS* 2019 — BI-2852 Switch-I/II groove (`PMID 31332011`; `PDB 6GJ8`).
5. Tran TH. et al., *PNAS* 2020 — BI-2852 non-functional KRAS dimerization caveat (`PMID 32047043`).
6. Holderfield M. et al., *Nature* 2024 — RMC-7977 RAS(ON) Tri-Complex (`PMID 38589574`; `PDB 8TBK` [G12C]).
7. Tanada M. et al., *J Am Chem Soc* 2023 — LUNA18 oral macrocyclic peptide (`PMID 37463267`).
8. Dilly J. et al., *Cancer Discov* 2024 — Mechanisms of Resistance to Oncogenic KRAS Inhibition in PDAC (`PMID 38975874`).
9. Li C. et al., *Sci Transl Med* 2025 — AGER-dependent macropinocytosis drives resistance to KRAS G12D therapy (`PMID 39879317`).
10. Principe DR. et al., *Mol Cancer Ther* 2026 — MRTX1133 resistance increases sensitivity to BET inhibition (`PMID 41527355`).
11. Chen T. et al., *J Clin Invest* 2026 — HDAC5 deficiency & c-Myc acetylation resistance (`PMID 41379561`).
12. Karasic TB. et al., *JAMA Oncol* 2019 — Phase II RCT: Gem/Nab-P ± Hydroxychloroquine in metastatic PDAC (`PMID 31120501`).
13. Zeh HJ. et al., *Clin Cancer Res* 2020 — Preoperative Phase II HCQ in PDAC (`PMID 32156749`).
14. Wong CH. et al., *Biostatistics* 2019 — Historical clinical trial success rates (`PMID 29394327`; Corrigendum `PMID 30445524`).
"""

    # -------------------------------------------------------------------------
    # REPORT_EN.md
    # -------------------------------------------------------------------------
    report_en = f"""# Pancreatic Ductal Adenocarcinoma (`PDAC`) — `KRAS G12D` Computational Structural Analysis & Hypothesis-Prioritization Draft

> ⚠️ **Important Scientific Scope & Limitations:**  
> This repository is an **in-silico structural analysis and hypothesis-prioritization draft** built on open public datasets (`RCSB PDB`, `ClinicalTrials.gov v2`, `NCBI PubMed`, `NIH PubChem`) — NOT a validated drug discovery claim.  
> 1. **Measured contact geometry only (`≤ 4.5 Å`):** No heuristic ΔΔG or fold-Kd multipliers are fabricated. Absence of direct steric contact does NOT exclude allosteric effects or alternative pocket-specific resistance mutations (e.g., `Y64` or `CypA` in Tri-Complexes).  
> 2. **Heuristic rubric scores (`0–100`), NOT empirical clinical probabilities:** Historical oncology Phase I → Approval probability is ~3.4%–5.3% (*Wong et al., Biostatistics 2019, PMID `29394327`; Corrigendum PMID `30445524`*).  
> 3. **Dual-scope trial queries:** Keyword searches miss studies registered under internal codes or broad *"KRAS-mutant solid tumor"* labels; therefore both narrow (`KRAS G12D`) and broader (`KRAS + pancreatic`) counts are reported alongside prior negative/mixed PDAC RCT history (e.g., hydroxychloroquine, *PMID `31120501`*).

---

## 1. Verified Experimental Structures (`RCSB PDB`)

Position-12 identity is programmatically verified directly from atomic coordinates in `scripts/01_structural_pocket_analysis.py`:
- **`7RPZ` (`1.30 Å`, Verified `G12D`):** KRAS G12D (GDP/OFF) + MRTX1133 (`6IC`, *PMID `34889605`*) — `23` residues / `299` contacts; `Asp12` salt bridge at `2.70 Å`.
- **`7T47` (`1.27 Å`, Verified `G12D`):** KRAS G12D (GppCp/ON) + MRTX1133 (`6IC`) — `22` residues / `309` contacts; `Asp12` at `2.73 Å`.
- **`8QVU` (`2.24 Å`, Verified `G12D`):** **True KRAS G12D (`C118S`, GDP) + ACBI3 PROTAC (`WYL`) + `pVHL:EloC:EloB`** crystal structure (*Popow et al., Science 2024, PMID `39298590`*) — `16` residues / `245` contacts + `74` VHL-complex contacts.
- **`8QU8` (`3.50 Å` cryo-EM, Verified `G12V` Reference):** KRAS **`G12V`** (NOT G12D) + ACBI3 + full `VHL/EloB/EloC/Cul2/Rbx1` (*PMID `39298590`*), retained strictly as a full-Cullin arm reference.
- **`6GJ8` (`1.65 Å`, Verified `G12D`):** KRAS G12D (GppCp/ON) + BI-2852 (`F0K`, *PMID `31332011`*). **Caveat:** weak micromolar cellular activity (~6–10 µM) and induces non-functional KRAS dimers (*Tran et al., PNAS 2020, PMID `32047043`*).
- **`8TBK` (`1.26 Å`, Verified `G12C` Structural Proxy):** KRAS **`G12C`** (NOT G12D) + RMC-7977 + CypA (*Holderfield et al., Nature 2024, PMID `38589574`*), used explicitly as a structural proxy for the Switch-I/CypA Tri-Complex interface.

---

## 2. Directly Measured Crystallographic Contact Matrix

![Fig 1. Directly Measured Crystallographic Contacts Across 6 KRAS Structures](../figures/fig1_pocket_contacts_and_resistance.svg)

{fmt_contact_table()}

![Fig 2. MRTX1133 Solvent Exposure & True G12D VHL Lysines](../figures/fig2_protac_exit_vectors.svg)

- **Most solvent-exposed MRTX1133 atoms in `7RPZ` (`G12D`):** `C29` (`80.6/100`), `C30` (`77.2`), `C31` (`63.7`), `N06` (`57.9`).
- **Closest KRAS G12D surface lysines to `pVHL:EloC:EloB` in `8QVU`:** {qvu_lys_str}.

---

## 3. Dual-Scope ClinicalTrials.gov v2 & PubMed Query Audit

![Fig 3. Dual-Scope ClinicalTrials.gov Query Audit](../figures/fig3_whitespace_landscape.svg)

{fmt_ws_table("en")}

---

## 4. Live PubChem ADMET Profile & Cited Caveats

![Fig 4. Live PubChem Physicochemical Space](../figures/fig4_candidate_admet_space.svg)

{fmt_admet_table()}

---

## 5. Assumption-Based Hypothesis Prioritization Rubric (NOT Clinical Probability)

![Fig 5. Heuristic Hypothesis Prioritization Rubric & Weight Sensitivity](../figures/fig5_hypothesis_probabilities.svg)

{fmt_rubric_table("en")}

---

## 6. Three-Tier Wet-Lab Experimental Validation Draft

### Tier 1 — Biochemical & Biophysical (`{roadmap['tier1_biochemical']['duration_weeks']} Weeks`)
""" + "\n".join(
        f"- **{a['assay']}** → *Go Gate:* `{a['go_criteria']}`" for a in roadmap["tier1_biochemical"]["assays"]
    ) + f"""

### Tier 2 — PDAC Cellular & Isogenic Resistance (`{roadmap['tier2_cellular']['duration_weeks']} Weeks`)
""" + "\n".join(
        f"- **{a['assay']}** → *Go Gate:* `{a['go_criteria']}`" for a in roadmap["tier2_cellular"]["assays"]
    ) + f"""

### Tier 3 — Patient-Derived Organoids (PDOs) & Orthotopic KPC (`{roadmap['tier3_translational']['duration_weeks']} Weeks`)
""" + "\n".join(
        f"- **{a['assay']}** → *Go Gate:* `{a['go_criteria']}`" for a in roadmap["tier3_translational"]["assays"]
    ) + """

---

## 7. Verified PubMed & PDB References

- `PMID 34889605` (Wang et al., *J Med Chem* 2022 — MRTX1133; `PDB 7RPZ`, `7T47`)
- `PMID 37831007` (Wei et al., *Clin Cancer Res* 2024 — MRTX1133 in PDAC)
- `PMID 39298590` (Popow et al., *Science* 2024 — ACBI3; `PDB 8QVU` [G12D], `PDB 8QU8` [G12V])
- `PMID 31332011` (Kessler et al., *PNAS* 2019 — BI-2852; `PDB 6GJ8`)
- `PMID 32047043` (Tran et al., *PNAS* 2020 — BI-2852 non-functional dimer caveat)
- `PMID 38589574` (Holderfield et al., *Nature* 2024 — RMC-7977; `PDB 8TBK` [G12C])
- `PMID 37463267` (Tanada et al., *JACS* 2023 — LUNA18)
- `PMID 38975874` (Dilly et al., *Cancer Discov* 2024 — KRAS resistance mechanisms in PDAC)
- `PMID 39879317` (Li et al., *Sci Transl Med* 2025 — AGER-dependent macropinocytosis resistance)
- `PMID 41527355` (Principe et al., *Mol Cancer Ther* 2026 — MRTX1133 resistance & BET sensitivity)
- `PMID 41379561` (Chen et al., *J Clin Invest* 2026 — HDAC5/c-Myc acetylation resistance)
- `PMID 31120501` (Karasic et al., *JAMA Oncol* 2019 — Negative Phase II HCQ+chemo OS RCT in metastatic PDAC)
- `PMID 32156749` (Zeh et al., *Clin Cancer Res* 2020 — Preoperative Phase II HCQ in PDAC)
- `PMID 29394327` / `30445524` (Wong et al., *Biostatistics* 2019 — Oncology clinical trial success rates)
"""

    # -------------------------------------------------------------------------
    # README.md
    # -------------------------------------------------------------------------
    readme_md = f"""# KRAS G12D–PDAC Hesaplamalı Yapı Analizi ve Hipotez Önceliklendirme Taslağı

*(Reproducible Python Structural Geometry, Dual-Scope Trial Audit, PubChem ADMET & Assumption-Based Hypothesis-Prioritization Draft for KRAS G12D Pancreatic Cancer)*

[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=for-the-badge&logo=python&logoColor=white)](run_all.py)
[![Verified PDBs](https://img.shields.io/badge/PDBs-7RPZ_%7C_7T47_%7C_8QVU_%7C_6GJ8_(G12D)-0F766E?style=for-the-badge)](data/structural_summary.json)
[![ClinicalTrials](https://img.shields.io/badge/ClinicalTrials.gov-{clin_sum['total_kras_g12d_trials']}_G12D_Trials-1D4ED8?style=for-the-badge)](data/clinical_trials_kras_g12d.csv)

> ⚠️ **Bilimsel Dürüstlük Notu:** Bu depo bir ilaç keşfi iddiası değil; açık erişimli veritabanlarını (`RCSB PDB`, `ClinicalTrials.gov v2`, `NCBI PubMed`, `NIH PubChem`) Python ile analiz eden **hesaplamalı bir hipotez önceliklendirme taslağıdır**. Temas verileri doğrudan kristal koordinatlarından ölçülmüştür (heuristik ΔΔG/kat-kayıp tahmini yapılmaz); önceliklendirme skorları (`0–100`) ise varsayımlara dayalı, deneysel olarak doğrulanmamış bir sıralama rubriğidir (gerçek klinik olasılık değildir; bkz. Wong et al. `PMID 29394327`).
>
> 📖 **Tam Raporlar:** 🇹🇷 **[Türkçe Taslak (`reports/REPORT_TR.md`)](reports/REPORT_TR.md)** · 🇬🇧 **[English Draft (`reports/REPORT_EN.md`)](reports/REPORT_EN.md)**

---

## 🔍 Neler Doğrudan Ölçülür? / What This Pipeline Computes

1. **Alel Doğrulamalı 3B Temas Geometrisi (`scripts/01_structural_pocket_analysis.py`):** `7RPZ`, `7T47`, `6GJ8`, **`8QVU` (`KRAS G12D` + `ACBI3` + `pVHL`, 2.24 Å)** yapıları ile referans/vekil olarak açıkça etiketlenen `8QU8` (`G12V` tam Cullin-2 cryo-EM) ve `8TBK` (`G12C` CypA tri-kompleks vekili) üzerinden yalnızca gerçek ağır-atom temasları (`≤ 4.5 Å`), `Asp12` mesafesi (`2.70 Å`), `MRTX1133` solvent-açık atomları (`C29`/`C30`) ve `8QVU` VHL yüzey lizinleri (`LYS101` `8.00 Å`) ölçülür.
2. **Çift-Kapsamlı Klinik & PubMed Sorgusu (`scripts/02_clinical_literature_whitespace.py`):** Anahtar kelime körlüğünü önlemek için hem dar `"KRAS G12D"` hem de geniş `"KRAS + pancreatic"` `ClinicalTrials.gov v2` sayımları ile canlı `PubMed` yayın sayıları birlikte raporlanır.
3. **Canlı PubChem ADMET & Literatür Kısıtları (`scripts/03_candidate_admet_screening.py`):** `18/19` molekül canlı PubChem API'den çekilir; `BI-2852` zayıf hücresel etki/dimer artefaktı (`PMID 32047043`) ve negatif metastatik PDAC HCQ RCT'si (`PMID 31120501`) gibi kritik kısıtlar açıkça belgelenir.
4. **Varsayımlara Dayalı Rubrik & Ağırlık Duyarlılığı (`scripts/04_monte_carlo_feasibility.py`):** Klinik başarı yüzdesi uydurmak yerine `0–100` şeffaf önceliklendirme rubriği ve `N = 10.000` ağırlık duyarlılığı aralığı üretilir.

---

## 📊 Doğrudan Ölçülen Grafikler ve Rubrik Özeti

![Fig 1](figures/fig1_pocket_contacts_and_resistance.svg)

![Fig 2](figures/fig2_protac_exit_vectors.svg)

![Fig 3](figures/fig3_whitespace_landscape.svg)

![Fig 4](figures/fig4_candidate_admet_space.svg)

![Fig 5](figures/fig5_hypothesis_probabilities.svg)

{fmt_rubric_table("tr")}

*\\*Rubrik skoru varsayımlara dayalı, deneysel olarak doğrulanmamış bir önceliklendirme sırasıdır; gerçek klinik başarı olasılığı değildir.*

---

## ▶️ Tekrarlanabilir Çalıştırma

```bash
pip install -r requirements.txt
python run_all.py
```
"""

    (REP_DIR / "REPORT_TR.md").write_text(report_tr, encoding="utf-8")
    (REP_DIR / "REPORT_EN.md").write_text(report_en, encoding="utf-8")
    (ROOT / "README.md").write_text(readme_md, encoding="utf-8")


def main():
    print("=== [05] Generating Honest, Verified SVG Figures & Cited Reports ===")
    summaries = json.loads((DATA_DIR / "structural_summary.json").read_text(encoding="utf-8"))
    contacts_df = pd.read_csv(DATA_DIR / "pocket_contacts.csv")
    contact_mat = pd.read_csv(DATA_DIR / "resistance_contact_matrix.csv")
    ev_df = pd.read_csv(DATA_DIR / "protac_exit_vectors_7rpz.csv")
    clin_sum = json.loads((DATA_DIR / "clinical_landscape_summary.json").read_text(encoding="utf-8"))
    ws_df = pd.read_csv(DATA_DIR / "whitespace_matrix.csv")
    admet_df = pd.read_csv(DATA_DIR / "candidate_molecules_admet.csv")
    rubric_df = pd.read_csv(DATA_DIR / "hypothesis_prioritization_rubric.csv")
    roadmap = json.loads((DATA_DIR / "experimental_roadmap.json").read_text(encoding="utf-8"))

    build_fig1(contact_mat, contacts_df)
    build_fig2(ev_df, summaries)
    build_fig3(ws_df)
    build_fig4(admet_df)
    build_fig5(rubric_df)
    build_reports(summaries, contact_mat, ev_df, clin_sum, ws_df, admet_df, rubric_df, roadmap)
    print("  Regenerated figures/fig1..fig5.svg, reports/REPORT_TR.md, reports/REPORT_EN.md, and README.md!")


if __name__ == "__main__":
    main()
