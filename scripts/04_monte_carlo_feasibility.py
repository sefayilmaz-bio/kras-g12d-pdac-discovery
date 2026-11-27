"""
04_monte_carlo_feasibility.py
-----------------------------
Transparent Multi-Criteria Heuristic Prioritization & Weight-Sensitivity Analysis
(N = 10,000 Dirichlet weight perturbations across 5 explicit rubric axes).

CRITICAL SCIENTIFIC HONESTY NOTE:
  This script intentionally does NOT output synthetic "preclinical %" or
  "clinical %" success probabilities derived from subjective priors.
  Instead, it produces a transparent 0-100 HEURISTIC PRIORITY SCORE (with
  5th-95th percentile rank sensitivity under random rubric-weight perturbations)
  so researchers can compare and stress-test hypothesis rankings openly.

  For real empirical oncology clinical attrition context, see Wong et al.,
  Biostatistics 2019 (PMID 29394327; Corrigendum PMID 30445524): overall
  oncology Phase I -> Approval historical probability is ~3.4%-5.3% (and
  historically even lower in metastatic PDAC).

Outputs (written to data/):
  - hypothesis_prioritization_rubric.csv
  - experimental_roadmap.json
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"

RNG = np.random.default_rng(20261127)
N_PERTURB = 10_000


def main():
    print("=== [04] Transparent Rubric Prioritization & Weight-Sensitivity Analysis ===")
    df_ws = pd.read_csv(DATA_DIR / "whitespace_matrix.csv").set_index("topic_id")
    df_admet = pd.read_csv(DATA_DIR / "candidate_molecules_admet.csv").set_index("name")

    def pk_of(mol_name: str, default: float = 55.0) -> float:
        if mol_name in df_admet.index:
            return float(df_admet.loc[mol_name, "pk_delivery_heuristic"])
        return default

    def ws_of(topic_id: str) -> tuple[float, int, int, int]:
        if topic_id in df_ws.index:
            r = df_ws.loc[topic_id]
            return (
                float(r["query_gap_heuristic"]),
                int(r["narrow_g12d_trials"]),
                int(r["broad_kras_pdac_trials"]),
                int(r["epmc_papers"]),
            )
        return 50.0, 0, 0, 0

    # Explicit, transparent, assumption-based 0-100 rubric inputs (NOT measured probabilities):
    #   mech_evidence: strength of published preclinical/clinical mechanistic rationale (cited by PMID)
    #   orthogonality: structural/pathway independence from canonical Switch-II resistance (allosteric caveats apply)
    #   pk_delivery:   derived from live PubChem Ro5/bRo5 physicochemical profile (plus known PK caveats)
    #   assay_readiness: near-term wet-lab testability using available reagents/cell lines
    hypotheses = [
        {
            "id": "H1",
            "title_tr": "KRAS G12D İnhibitörü + BET İnhibisyonu (Pelabresib) Epigenetik Direnç Kırma",
            "title_en": "KRAS G12D Inhibitor + BET Inhibition (Pelabresib) for Epigenetic Resistance",
            "modality": "Epigenetic Combo",
            "ws_id": "WS02",
            "molecules": "MRTX1133 / INCB161734 + Pelabresib (CPI-0610)",
            "key_pmids": "PMID 41527355 (Principe 2026); PMID 41379561 (Chen 2026)",
            "mech_evidence": 82.0,
            "orthogonality": 78.0,
            "pk_delivery": pk_of("Pelabresib (CPI-0610)"),
            "assay_readiness": 90.0,
            "major_caveat": "Overlapping hematologic/thrombocytopenia toxicity of BET inhibitors requires intermittent dosing schedules.",
            "key_experiment": "Bliss/Loewe synergy in MRTX1133-resistant AsPC-1/PANC-1 + H3K27ac/MYC transcriptional profiling",
        },
        {
            "id": "H2",
            "title_tr": "KRAS G12D(ON) Tri-Kompleks + YAP/TEAD (VT3989) Hippo Kaçış Blokajı",
            "title_en": "KRAS G12D(ON) Tri-Complex + YAP/TEAD (VT3989) Hippo-Bypass Blockade",
            "modality": "Tri-Complex + Synthetic-Lethal",
            "ws_id": "WS03",
            "molecules": "RMC-9805 / RMC-7977 + VT3989",
            "key_pmids": "PMID 38589574 (Holderfield 2024); PMID 38975874 (Dilly 2024)",
            "mech_evidence": 84.0,
            "orthogonality": 84.0,
            "pk_delivery": round(0.5 * (pk_of("RMC-9805 (Zoldonrasib)") + pk_of("VT3989")), 1),
            "assay_readiness": 84.0,
            "major_caveat": "Tri-complex resistance can still arise via Switch-I/CypA (PPIA) mutations; TEAD renal/proteinuria toxicity needs monitoring.",
            "key_experiment": "28-day clonogenic relapse prevention + CTGF/CYR61 suppression in G12D PDAC organoids",
        },
        {
            "id": "H3",
            "title_tr": "KRAS G12D + Pan-ERBB (Afatinib) / SHP2 (TNO155) Dikey Geri Bildirim Blokajı",
            "title_en": "KRAS G12D + Pan-ERBB (Afatinib) or SHP2 (TNO155) Vertical Feedback Blockade",
            "modality": "Vertical RTK/MAPK Combo",
            "ws_id": "WS10",
            "molecules": "INCB161734 / MRTX1133 + Afatinib or TNO155",
            "key_pmids": "PMID 38975874 (Dilly 2024); PMID 37831007 (Wei 2024)",
            "mech_evidence": 88.0,
            "orthogonality": 66.0,
            "pk_delivery": round(0.5 * (pk_of("Afatinib") + pk_of("TNO155")), 1),
            "assay_readiness": 92.0,
            "major_caveat": "Already heavily crowded clinically (23 G12D trials with EGFR/ERBB); dermatologic & GI toxicity limits dose intensity.",
            "key_experiment": "pEGFR/pHER2/pERK rebound time-course (2h, 24h, 72h) + PDAC organoid viability synergy",
        },
        {
            "id": "H4",
            "title_tr": "KRAS G12D + Seçici ULK1/2 Otofaji/Makropinositoz Blokajı (HCQ Yerine DCC-3116)",
            "title_en": "KRAS G12D + Selective ULK1/2 Blockade (Avoiding Prior Negative HCQ-Chemo Pattern)",
            "modality": "Metabolic / Autophagy Combo",
            "ws_id": "WS06",
            "molecules": "MRTX1133 / INCB161734 + DCC-3116 (preferred over plain HCQ)",
            "key_pmids": "PMID 39879317 (Li 2025); CAUTION: PMID 31120501 (Karasic 2019 negative HCQ RCT)",
            "mech_evidence": 72.0,
            "orthogonality": 74.0,
            "pk_delivery": 72.0,
            "assay_readiness": 85.0,
            "major_caveat": "Plain hydroxychloroquine + chemo FAILED to improve OS in a randomized metastatic PDAC RCT (PMID 31120501); selective ULK1/2 or macropinocytosis blockers need direct proof.",
            "key_experiment": "DQ-BSA macropinocytosis & LC3-II/p62 flux in MRTX1133-treated PDAC PDOs comparing ULK1/2 vs HCQ",
        },
        {
            "id": "H5",
            "title_tr": "G12D PDB 8QVU / 7RPZ Çıkış Vektörlü (C29/C30) Yeni Nesil VHL PROTAC Optimizasyonu",
            "title_en": "Next-Gen G12D VHL PROTAC Guided by PDB 8QVU (G12D) & 7RPZ C29/C30 Exit Vectors",
            "modality": "PROTAC Degrader",
            "ws_id": "WS12",
            "molecules": "MRTX1133 C29/C30 exit-vector warhead + VHL recruiter (cf. ACBI3 PDB 8QVU)",
            "key_pmids": "PMID 39298590 (Popow 2024; PDB 8QVU/8QU8); PMID 34889605 (PDB 7RPZ)",
            "mech_evidence": 83.0,
            "orthogonality": 58.0,
            "pk_delivery": pk_of("ACBI3"),
            "assay_readiness": 68.0,
            "major_caveat": "Switch-II-anchored PROTACs (like ACBI3 in PDB 8QVU) still make heavy contacts with Y96/H95/Q99 and face bRo5 IV/stroma delivery limits.",
            "key_experiment": "HiBiT-KRAS G12D DC50/Dmax + SPR VHL ternary cooperativity + isogenic G12D/Y96D panel",
        },
        {
            "id": "H6",
            "title_tr": "Kovalent Asp12 Tri-Kompleks + Stromal FAK (Defactinib) Desmoplazi Eş-Hedefleme",
            "title_en": "Covalent Asp12 Tri-Complex + Stromal FAK (Defactinib) Co-Targeting",
            "modality": "Tri-Complex + Microenvironment",
            "ws_id": "WS09",
            "molecules": "RMC-9805 (Zoldonrasib) + Defactinib",
            "key_pmids": "PMID 38294344 (Kumarasamy 2024); NCT06040541",
            "mech_evidence": 78.0,
            "orthogonality": 79.0,
            "pk_delivery": 60.0,
            "assay_readiness": 74.0,
            "major_caveat": "Requires 3D CAF-organoid co-culture or immunocompetent KPC mouse models; 2D monocultures cannot capture stromal benefit.",
            "key_experiment": "PDAC tumoroid + pancreatic stellate cell (CAF) 3D co-culture collagen-I invasion & apoptosis assay",
        },
        {
            "id": "H7",
            "title_tr": "KRAS G12D + Ferroptoz Duyarlılaştırma (Yeni Nesil SLC7A11/GPX4 — Sulfasalazin PK Kısıtı)",
            "title_en": "KRAS G12D + Ferroptosis Sensitization (Noting Sulfasalazine Systemic PK Limits)",
            "modality": "Metabolic / Repurposing",
            "ws_id": "WS07",
            "molecules": "MRTX1133 + next-gen SLC7A11 inhibitor (Sulfasalazine as tool probe only)",
            "key_pmids": "PMID 32241947 (Badgley 2020 Science — cysteine depletion in PDAC)",
            "mech_evidence": 74.0,
            "orthogonality": 72.0,
            "pk_delivery": 44.0,  # Penalized realistically for Sulfasalazine colonic cleavage / poor systemic Cmax
            "assay_readiness": 88.0,
            "major_caveat": "Oral sulfasalazine is mostly cleaved by colonic bacteria, yielding low intratumoral levels in PDAC; requires a systemic SLC7A11/cysteinase analog.",
            "key_experiment": "C11-BODIPY 581/591 lipid peroxidation +/- Ferrostatin-1 rescue in PDAC PDOs",
        },
        {
            "id": "H8",
            "title_tr": "Switch-I/II Oluğu (BI-2852 Sınıfı) Çapalı VHL-PROTAC — Erken Kavram Tasarımı (Yüksek Risk)",
            "title_en": "Switch-I/II Groove (BI-2852-Class) VHL-PROTAC — Early High-Risk Concept",
            "modality": "PROTAC (Early MedChem Concept)",
            "ws_id": "WS04",
            "molecules": "Affinity-matured Switch-I/II binder (PDB 6GJ8) + VHL linker",
            "key_pmids": "PMID 31332011 (Kessler 2019); CAVEAT: PMID 32047043 (Tran 2020 dimer artifact)",
            "mech_evidence": 58.0,
            "orthogonality": 86.0,
            "pk_delivery": pk_of("ACBI3"),
            "assay_readiness": 52.0,
            "major_caveat": "HIGH RISK: Parent BI-2852 has weak micromolar cellular potency (~6-10 uM) and induces non-functional dimers (PMID 32047043); requires >20x warhead affinity maturation first.",
            "key_experiment": "Structure-guided BI-2852 monomer optimization (Kd < 50 nM without dimerization) BEFORE linker synthesis",
        },
        {
            "id": "H9",
            "title_tr": "Oral Makrosiklik Peptit (LUNA18 Sınıfı) — Asp12 Seçicilik Mühendisliği (Yüksek Risk)",
            "title_en": "Oral Macrocyclic Peptide (LUNA18-Class) Engineered for Asp12 Selectivity (High Risk)",
            "modality": "Cyclic Peptide / Macrocycle",
            "ws_id": "WS08",
            "molecules": "N-methylated 11-mer cyclic peptide (cf. LUNA18 MW 1596 Da)",
            "key_pmids": "PMID 37463267 (Tanada 2023 JACS)",
            "mech_evidence": 68.0,
            "orthogonality": 80.0,
            "pk_delivery": pk_of("LUNA18"),
            "assay_readiness": 50.0,
            "major_caveat": "Extreme molecular weight (1596 Da, TPSA 316 A^2) makes cell permeability and oral bioavailability highly sensitive to single side-chain changes.",
            "key_experiment": "mRNA-display selection (G12D-GTP vs WT-KRAS) + PAMPA/Caco-2 permeability screening",
        },
        {
            "id": "H10",
            "title_tr": "Tek Ajan Switch-II Küçük Molekül Monoterapisi (Referans Kontrol Kolu)",
            "title_en": "Single-Agent Switch-II Small Molecule Monotherapy (Comparator Baseline)",
            "modality": "Direct Small Molecule (Baseline)",
            "ws_id": "WS14",
            "molecules": "MRTX1133 / INCB161734 monotherapy",
            "key_pmids": "PMID 34889605; PMID 38975874",
            "mech_evidence": 86.0,
            "orthogonality": 45.0,
            "pk_delivery": pk_of("MRTX1133"),
            "assay_readiness": 95.0,
            "major_caveat": "Monotherapy faces rapid adaptive RTK/epigenetic rebound and on-target Switch-II mutations; serves as baseline comparator.",
            "key_experiment": "Baseline 72h 3D IC50 + 28-day acquired resistance emergence assay",
        },
    ]

    # Dirichlet weight perturbations centered around equal-ish weights:
    # [mech_evidence=0.30, orthogonality=0.22, pk_delivery=0.18, assay_readiness=0.15, query_gap=0.15]
    base_weights = np.array([0.30, 0.22, 0.18, 0.15, 0.15])
    W = RNG.dirichlet(base_weights * 40.0, size=N_PERTURB)

    rows = []
    for h in hypotheses:
        gap_idx, n_narrow, n_broad, n_papers = ws_of(h["ws_id"])
        vec = np.array([
            h["mech_evidence"],
            h["orthogonality"],
            h["pk_delivery"],
            h["assay_readiness"],
            gap_idx,
        ])
        base_score = float(vec @ base_weights)
        sim_scores = W @ vec
        p5, p95 = np.percentile(sim_scores, [5, 95])

        rows.append({
            "hypothesis_id": h["id"],
            "title_tr": h["title_tr"],
            "title_en": h["title_en"],
            "modality": h["modality"],
            "ws_topic_id": h["ws_id"],
            "candidate_molecules": h["molecules"],
            "key_pmids": h["key_pmids"],
            "narrow_g12d_trials": n_narrow,
            "broad_kras_pdac_trials": n_broad,
            "epmc_papers": n_papers,
            "query_gap_heuristic": gap_idx,
            "mech_evidence_score": h["mech_evidence"],
            "orthogonality_score": h["orthogonality"],
            "pk_delivery_score": h["pk_delivery"],
            "assay_readiness_score": h["assay_readiness"],
            "heuristic_priority_0_100": round(base_score, 1),
            "weight_sensitivity_ci90": f"{p5:.1f}-{p95:.1f}",
            "score_disclaimer": "Assumed Heuristic Rubric (NOT Empirical Clinical Probability)",
            "major_caveat": h["major_caveat"],
            "key_experiment": h["key_experiment"],
        })

    df_out = pd.DataFrame(rows).sort_values("heuristic_priority_0_100", ascending=False)
    df_out.to_csv(DATA_DIR / "hypothesis_prioritization_rubric.csv", index=False)

    # Remove deprecated fake-probability CSV if it exists
    old_mc = DATA_DIR / "hypothesis_feasibility_mc.csv"
    if old_mc.exists():
        old_mc.unlink()

    for _, r in df_out.iterrows():
        print(
            f"  {r['hypothesis_id']} | Priority={r['heuristic_priority_0_100']:5.1f} [{r['weight_sensitivity_ci90']}] | "
            f"G12D_tr={r['narrow_g12d_trials']:2d} Broad_tr={r['broad_kras_pdac_trials']:3d} | {r['title_en']}"
        )

    roadmap = {
        "historical_oncology_context": "Wong et al., Biostatistics 2019 (PMID 29394327; Corrigendum PMID 30445524): overall oncology Phase I -> Approval probability ~3.4%-5.3%.",
        "tier1_biochemical": {
            "duration_weeks": "4-8",
            "assays": [
                {"assay": "KRAS G12D (GDP & GppCp) vs WT-KRAS TR-FRET Binding & SOS1-Exchange", "go_criteria": "IC50 < 50 nM on G12D; >50x selectivity vs WT KRAS"},
                {"assay": "SPR (Biacore) Kinetics on G12D, G12D/Y96D, G12D/R68S, G12D/H95Q, G12D/Y64A", "go_criteria": "Directly measure experimental fold-change in Kd (including allosteric mutants)"},
                {"assay": "NanoDSF Thermal Shift + VHL/CypA Ternary Complex AlphaLISA + Native MS Monomer/Dimer Check", "go_criteria": "Ternary cooperativity alpha >= 1.5; confirm absence of BI-2852-like dimer artifacts"},
            ],
        },
        "tier2_cellular": {
            "duration_weeks": "6-10",
            "assays": [
                {"assay": "PDAC Cell Panel (AsPC-1, PANC-1, HPAC, SW1990) 3D Spheroid CTG + pERK HTRF", "go_criteria": "3D IC50 < 200 nM; pERK suppression >80% at 24h"},
                {"assay": "Isogenic CRISPR Knock-in KRAS G12D/Y96D & HiBiT-KRAS Degradation Kinetics", "go_criteria": "DC50 < 100 nM, Dmax > 80% within 6h (PROTACs)"},
                {"assay": "Combo Synergy (Bliss/Loewe) + 28-Day Clonogenic Relapse Assay (BET, YAP/TEAD, ULK1/2)", "go_criteria": "Bliss Synergy > +15; >80% reduction in 28-day persister colonies"},
            ],
        },
        "tier3_translational": {
            "duration_weeks": "12-20",
            "assays": [
                {"assay": "Patient-Derived PDAC Organoids (PDOs) + Pancreatic Stellate Cell (CAF) Co-Culture", "go_criteria": "Sustained apoptosis across >=4/6 G12D PDO lines"},
                {"assay": "Mouse PK / Desmoplastic Intratumoral Exposure (KPC Orthotopic PDAC Model)", "go_criteria": "Free intratumoral drug concentration > 3x cellular IC90 for >= 12h"},
                {"assay": "In-Vivo Efficacy & Biomarker PD (pERK, MYC, CYR61, Cleaved PARP) + Tolerability", "go_criteria": "Durable TGI > 85% with acceptable hematologic/GI safety margin"},
            ],
        },
    }
    (DATA_DIR / "experimental_roadmap.json").write_text(json.dumps(roadmap, indent=2), encoding="utf-8")
    print("  Saved hypothesis_prioritization_rubric.csv and experimental_roadmap.json.")


if __name__ == "__main__":
    main()
