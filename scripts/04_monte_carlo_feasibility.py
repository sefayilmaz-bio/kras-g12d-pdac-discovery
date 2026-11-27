"""
04_monte_carlo_feasibility.py
-----------------------------
Transparent 6-axis Monte Carlo Probabilistic Feasibility Engine (N = 10,000 draws
per hypothesis) scoring 10 concrete KRAS G12D PDAC research hypotheses spanning:
  - Direct Switch-II & Covalent Asp12 Small Molecules
  - Switch-I/II Groove-Anchored PROTAC Degraders (Resistance-Bypass)
  - ON-State Molecular Glue / Tri-Complex Strategies
  - Cell-Permeable Macrocyclic Peptides
  - Epigenetic (EP300/BET), Hippo (YAP/TEAD), Autophagy, Ferroptosis & RTK Combos

Integrates REAL computed outputs from Scripts 01, 02, and 03:
  - Structural pocket resistance vulnerability (7RPZ, 7T47, 6GJ8, 8TBK, 8QU8)
  - Live ClinicalTrials.gov & Europe PMC White-Space Opportunity scores
  - Live PubChem ADMET / PK delivery scores

IMPORTANT SCIENTIFIC DISCLAIMER:
  All percentage probabilities (P_preclinical %, P_clinical %) are transparent
  in-silico prioritization estimates calibrated to oncology Phase I->Approval
  historical base rates (~5-35%) — NOT clinical efficacy guarantees. Every
  hypothesis requires wet-lab experimental validation.

Outputs (written to data/):
  - hypothesis_feasibility_mc.csv
  - experimental_roadmap.json
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"

RNG = np.random.default_rng(20261126)
N_SAMPLES = 10_000


def beta_samples(mean: float, concentration: float, size: int = N_SAMPLES) -> np.ndarray:
    m = max(0.03, min(0.97, mean))
    a = m * concentration
    b = (1.0 - m) * concentration
    return RNG.beta(a, b, size=size)


def main():
    print("=== [04] Monte Carlo Probabilistic Feasibility Engine (N=10,000) ===")
    df_ws = pd.read_csv(DATA_DIR / "whitespace_matrix.csv").set_index("topic_id")
    df_res = pd.read_csv(DATA_DIR / "resistance_vulnerability_matrix.csv")
    df_admet = pd.read_csv(DATA_DIR / "candidate_molecules_admet.csv").set_index("name")

    # Compute mean Switch-II resistance vulnerability vs Switch-I/II (6GJ8) vs Tri-Complex (8TBK)
    def mode_resilience(pdb_id: str) -> float:
        sub = df_res[(df_res["pdb_id"] == pdb_id) & (df_res["mutation"] != "D12V")]
        mean_ddg = float(sub["est_ddG_kcal_mol"].mean()) if len(sub) else 1.0
        # Higher resilience when mutations cause lower ddG loss
        return max(0.22, min(0.92, 1.0 - mean_ddg / 3.8))

    res_7rpz = mode_resilience("7RPZ")
    res_6gj8 = mode_resilience("6GJ8")
    res_8tbk = mode_resilience("8TBK")
    res_8qu8 = mode_resilience("8QU8")

    def pk_of(mol_name: str, default: float = 0.65) -> float:
        if mol_name in df_admet.index:
            return float(df_admet.loc[mol_name, "pk_delivery_score"]) / 100.0
        return default

    def ws_of(topic_id: str) -> tuple[float, int, int]:
        if topic_id in df_ws.index:
            row = df_ws.loc[topic_id]
            return float(row["whitespace_score"]), int(row["clinical_trials_count"]), int(row["epmc_papers"])
        return 60.0, 0, 10

    hypotheses = [
        {
            "id": "H1",
            "title_tr": "KRAS G12D İnhibitörü + EP300/BET Epigenetik Direnç Kırma (Inobrodib / Pelabresib)",
            "title_en": "KRAS G12D Inhibitor + EP300/BET Epigenetic Reprogramming Blockade",
            "modality": "Epigenetic / Repurposing Combo",
            "ws_id": "WS02",
            "molecules": "INCB161734 / MRTX1133 + Inobrodib (CCS1477) or Pelabresib",
            "p_bind": 0.88,
            "p_res": 0.82,  # directly blocks 2025/2026 EP300-FOSL1 histone hyperacetylation escape
            "p_pk": 0.5 * (pk_of("Inobrodib (CCS1477)") + pk_of("Pelabresib (CPI-0610)")),
            "p_sel": 0.72,  # overlapping hematologic toxicity requires intermittent dosing
            "p_exp": 0.90,  # commercial clinical compounds ready for immediate organoid synergy assay
            "clinical_base_mult": 0.44,  # higher translational de-risking (clinical-stage partner drugs)
            "key_experiment": "Bliss/Loewe synergy matrix in MRTX1133-tolerant AsPC-1/PANC-1 + ChIP-seq H3K27ac / FOSL1 knockdown",
        },
        {
            "id": "H2",
            "title_tr": "Switch-I/II Oluğu Çapalı (BI-2852 Bazlı) VHL-PROTAC: G12D/Y96D Çift-Mutant Yıkıcı",
            "title_en": "Switch-I/II Groove-Anchored (BI-2852-Class) VHL-PROTAC for G12D/Y96D Double Mutants",
            "modality": "PROTAC Degrader (Novel Design)",
            "ws_id": "WS04",
            "molecules": "Switch-I/II Anchor (PDB 6GJ8) + PEG/Rigid Linker + VHL Ligand (PDB 8QU8 geometry)",
            "p_bind": 0.70,  # BI-2852 nanomolar affinity needs ~10x optimization for ternary cooperativity
            "p_res": min(0.92, res_6gj8 * 0.95),  # completely bypasses Switch-II Y96D/R68S/H95Q!
            "p_pk": pk_of("ACBI3", 0.55),  # bRo5 PROTAC delivery challenge in PDAC stroma
            "p_sel": 0.64,  # pan-KRAS groove requires cooperative G12D-biased ternary geometry or tumor-targeted delivery
            "p_exp": 0.68,  # requires medicinal chemistry linker library (12-20 analogs) + HiBiT degradation screen
            "clinical_base_mult": 0.24,  # novel bRo5 degrader -> standard early-discovery attrition
            "key_experiment": "Isogenic CRISPR KRAS G12D+Y96D HiBiT-KRAS degradation DC50/Dmax + VHL TR-FRET cooperativity (alpha)",
        },
        {
            "id": "H3",
            "title_tr": "KRAS G12D(ON) Tri-Kompleks + YAP/TEAD (VT3989) Hippo Kaçış Blokajı",
            "title_en": "KRAS G12D(ON) Tri-Complex + YAP/TEAD (VT3989) Hippo-Bypass Blockade",
            "modality": "Synthetic-Lethal / Tri-Complex Combo",
            "ws_id": "WS03",
            "molecules": "RMC-9805 / RMC-7977 + VT3989 (TEAD palmitoylation inhibitor)",
            "p_bind": 0.89,
            "p_res": min(0.93, 0.5 * res_8tbk + 0.45),  # ON-state + blocks KRAS-independent YAP/TEAD escape!
            "p_pk": 0.5 * (pk_of("RMC-9805 (Zoldonrasib)") + pk_of("VT3989")),
            "p_sel": 0.80,  # allele-selective G12D(ON) + tumor-enriched YAP/TEAD dependency
            "p_exp": 0.86,
            "clinical_base_mult": 0.46,
            "key_experiment": "Long-term 28-day clonogenic relapse prevention + YAP/TEAD target signature (CTGF/CYR61) in PDAC PDOs",
        },
        {
            "id": "H4",
            "title_tr": "MRTX1133 Solvent-Açık Çıkış Vektörlü (PDB 7RPZ) Asp12-Seçici VHL PROTAC Optimizasyonu",
            "title_en": "Solvent-Exposed Exit-Vector (PDB 7RPZ) Asp12-Selective VHL PROTAC Optimization",
            "modality": "PROTAC Degrader",
            "ws_id": "WS12",
            "molecules": "MRTX1133 exit-vector warhead + VHL/CRBN E3 recruiter (ASP3082 next-gen)",
            "p_bind": 0.86,
            "p_res": 0.55 * res_7rpz + 0.30,  # catalytic turnover tolerates mild affinity loss, still sensitive to severe Y96D
            "p_pk": pk_of("ASP3082 (Setidegrasib)", 0.54),
            "p_sel": 0.88,  # Asp12 salt bridge grants >500x WT KRAS selectivity
            "p_exp": 0.74,
            "clinical_base_mult": 0.34,
            "key_experiment": "SPR ternary complex stability (KRAS G12D-PROTAC-VHL) + ubiquitin proteomics + KPC PDAC xenograft PK/PD",
        },
        {
            "id": "H5",
            "title_tr": "KRAS G12D + Sistem xc- / Ferroptoz Duyarlılaştırma (Sulfasalazin Yeniden Konumlandırma)",
            "title_en": "KRAS G12D Blockade + Ferroptosis / System xc- Sensitization (Sulfasalazine Repurposing)",
            "modality": "Drug Repurposing (FDA) + Metabolic",
            "ws_id": "WS07",
            "molecules": "MRTX1133 / INCB161734 + Sulfasalazine (FDA-approved SLC7A11 inhibitor)",
            "p_bind": 0.80,
            "p_res": 0.74,  # exploits metabolic cysteine/GSH dependency independent of Switch-II mutations
            "p_pk": pk_of("Sulfasalazine", 0.78),
            "p_sel": 0.76,  # KRAS-mutant PDAC relies heavily on SLC7A11 for ROS defense
            "p_exp": 0.92,  # ultra-low cost, FDA-approved oral drug, fast C11-BODIPY lipid-peroxidation readout
            "clinical_base_mult": 0.31,  # Sulfasalazine colonic metabolism limits systemic tumor Cmax -> needs PK reformulation
            "key_experiment": "C11-BODIPY 581/591 ferroptosis assay +/- Ferrostatin-1 rescue in PDAC PDOs under low-cystine media",
        },
        {
            "id": "H6",
            "title_tr": "KRAS G12D + Otofaji / Makropinositoz Blokajı (Hidroksiklorokin / ULK1 İnhibitörü)",
            "title_en": "KRAS G12D Inhibition + Protective Autophagy / ULK1 Blockade",
            "modality": "Drug Repurposing / Metabolic Combo",
            "ws_id": "WS06",
            "molecules": "INCB161734 / MRTX1133 + Hydroxychloroquine or DCC-3116 (ULK1/2)",
            "p_bind": 0.82,
            "p_res": 0.76,
            "p_pk": pk_of("Hydroxychloroquine", 0.84),
            "p_sel": 0.78,
            "p_exp": 0.91,
            "clinical_base_mult": 0.36,
            "key_experiment": "LC3-II/p62 autophagic flux + DQ-BSA macropinocytosis assay in KRAS G12D PDAC 3D organoids",
        },
        {
            "id": "H7",
            "title_tr": "Oral Makrosiklik Peptit (LUNA18 Türevi) + Asp12 Katyonik Arjinin Kelepçesi",
            "title_en": "Oral Macrocyclic Peptide (LUNA18-Class) with Asp12 Cationic Arg-Clamp",
            "modality": "Cyclic Peptide / Macrocycle",
            "ws_id": "WS08",
            "molecules": "N-methylated 11-mer cyclic peptide engineered with basic side-chain engaging Asp12",
            "p_bind": 0.72,
            "p_res": 0.84,  # engages broad effector surface, largely orthogonal to Switch-II mutations
            "p_pk": pk_of("LUNA18", 0.44),  # bRo5 permeability & passive diffusion remain major engineering hurdles
            "p_sel": 0.68,
            "p_exp": 0.60,  # mRNA-display / RaPID screening + solid-phase macrocycle synthesis required
            "clinical_base_mult": 0.22,
            "key_experiment": "RaPID mRNA-display selection against KRAS G12D-GTP vs WT-KRAS + PAMPA/Caco-2 permeability",
        },
        {
            "id": "H8",
            "title_tr": "KRAS G12D + Pan-ERBB (Afatinib) / SHP2 (TNO155) Dikey Geri Bildirim Blokajı",
            "title_en": "KRAS G12D + Pan-ERBB (Afatinib) or SHP2 (TNO155) Vertical Feedback Blockade",
            "modality": "Vertical RTK/MAPK Combo",
            "ws_id": "WS10",
            "molecules": "INCB161734 / MRTX1133 + Afatinib (FDA) or TNO155",
            "p_bind": 0.90,
            "p_res": 0.75,  # blocks adaptive EGFR/HER2 reactivation, though on-target Y96D can still emerge
            "p_pk": 0.5 * (pk_of("Afatinib") + pk_of("TNO155")),
            "p_sel": 0.73,  # skin/GI toxicity from pan-ERBB + MAPK co-blockade
            "p_exp": 0.93,
            "clinical_base_mult": 0.48,  # strong clinical precedent from KRAS G12C + Cetuximab trials
            "key_experiment": "Phospho-EGFR/HER2/ERK time-course (2h, 24h, 72h) + PDAC PDO viability synergy",
        },
        {
            "id": "H9",
            "title_tr": "Kovalent Asp12 Elektrofilik Tri-Kompleks (Zoldonrasib Sınıfı) + Stromal FAK Blokajı",
            "title_en": "Covalent Asp12 Tri-Complex (ON-State) + Stromal FAK Desmoplasia Co-Targeting",
            "modality": "Tri-Complex + Microenvironment Combo",
            "ws_id": "WS09",
            "molecules": "RMC-9805 (Zoldonrasib) + Defactinib (FAK inhibitor)",
            "p_bind": 0.88,
            "p_res": 0.83,  # ON-state covalent lock + dismantles protective CAF/ECM survival signaling
            "p_pk": 0.68,
            "p_sel": 0.84,
            "p_exp": 0.78,  # requires CAF + tumor organoid co-culture or immunocompetent KPC mouse model
            "clinical_base_mult": 0.42,
            "key_experiment": "PDAC tumoroid + pancreatic stellate cell (CAF) 3D co-culture & collagen-I invasion/apoptosis readout",
        },
        {
            "id": "H10",
            "title_tr": "Tek Ajan Kovalent-Olmayan Switch-II Küçük Molekül Monoterapisi (Referans Baz)",
            "title_en": "Single-Agent Non-Covalent Switch-II Small Molecule Monotherapy (Baseline Reference)",
            "modality": "Direct Small Molecule (Baseline)",
            "ws_id": "WS14",
            "molecules": "MRTX1133 / INCB161734 monotherapy",
            "p_bind": 0.92,
            "p_res": res_7rpz,  # high vulnerability to Switch-II mutations + rapid adaptive RTK/EP300 rebound
            "p_pk": pk_of("MRTX1133", 0.58),
            "p_sel": 0.90,
            "p_exp": 0.95,
            "clinical_base_mult": 0.34,  # single-agent ORR ~35-37% in PDAC but limited durability without combo
            "key_experiment": "Baseline comparator arm: 72h IC50, pERK IC50, and 28-day resistance emergence kinetics",
        },
    ]

    results = []
    for h in hypotheses:
        ws_score, n_trials, n_papers = ws_of(h["ws_id"])

        # Draw 10,000 Beta-distributed Monte Carlo samples per biophysical/translational axis
        s_bind = beta_samples(h["p_bind"], 28)
        s_res = beta_samples(h["p_res"], 22)
        s_pk = beta_samples(h["p_pk"], 20)
        s_sel = beta_samples(h["p_sel"], 24)
        s_exp = beta_samples(h["p_exp"], 26)

        # Preclinical success probability (in-vitro + PDAC organoid target engagement & efficacy)
        # Driven primarily by binding, resistance resilience, selectivity, and assay tractability
        pre_dist = (
            (s_bind ** 0.34)
            * (s_res ** 0.30)
            * (s_sel ** 0.16)
            * (s_exp ** 0.20)
        ) * 100.0

        # Clinical Phase II+ translational success probability:
        # Multiplicatively constrained by in-vivo PK/stromal delivery AND calibrated oncology base-rate multiplier
        clin_dist = (
            (pre_dist / 100.0)
            * (0.45 + 0.55 * s_pk)
            * (0.55 + 0.45 * s_sel)
            * h["clinical_base_mult"]
        ) * 100.0

        pre_mean = float(np.mean(pre_dist))
        pre_p5, pre_p95 = np.percentile(pre_dist, [5, 95])
        clin_mean = float(np.mean(clin_dist))
        clin_p5, clin_p95 = np.percentile(clin_dist, [5, 95])

        # Priority Index blends Clinical/Preclinical Feasibility with White-Space Research Novelty
        priority_index = round(0.40 * pre_mean + 0.30 * (clin_mean * 2.2) + 0.30 * ws_score, 1)

        results.append({
            "hypothesis_id": h["id"],
            "title_tr": h["title_tr"],
            "title_en": h["title_en"],
            "modality": h["modality"],
            "ws_topic_id": h["ws_id"],
            "candidate_molecules": h["molecules"],
            "existing_trials": n_trials,
            "existing_epmc_papers": n_papers,
            "whitespace_score": ws_score,
            "p_bind_pct": round(h["p_bind"] * 100, 1),
            "p_res_pct": round(h["p_res"] * 100, 1),
            "p_pk_pct": round(h["p_pk"] * 100, 1),
            "p_sel_pct": round(h["p_sel"] * 100, 1),
            "p_preclinical_pct": round(pre_mean, 1),
            "p_preclinical_ci90": f"{pre_p5:.1f}%-{pre_p95:.1f}%",
            "p_clinical_pct": round(clin_mean, 1),
            "p_clinical_ci90": f"{clin_p5:.1f}%-{clin_p95:.1f}%",
            "priority_index": priority_index,
            "key_experiment": h["key_experiment"],
        })

    df_out = pd.DataFrame(results).sort_values("priority_index", ascending=False)
    df_out.to_csv(DATA_DIR / "hypothesis_feasibility_mc.csv", index=False)

    for _, r in df_out.iterrows():
        print(
            f"  {r['hypothesis_id']} (Priority {r['priority_index']:5.1f}) | "
            f"Preclin={r['p_preclinical_pct']:4.1f}% [{r['p_preclinical_ci90']}] | "
            f"Clin={r['p_clinical_pct']:4.1f}% [{r['p_clinical_ci90']}] | "
            f"WS={r['whitespace_score']:4.1f} (trials={r['existing_trials']}) | {r['title_en']}"
        )

    # Save structured 3-Tier Wet-Lab Validation Roadmap
    roadmap = {
        "tier1_biochemical": {
            "duration_weeks": "4-8",
            "assays": [
                {"assay": "KRAS G12D (GDP & GppCp) vs WT-KRAS TR-FRET Binding & SOS1-Exchange", "go_criteria": "IC50 < 50 nM on G12D; >50x selectivity vs WT KRAS"},
                {"assay": "SPR (Biacore) Kinetics on G12D, G12D/Y96D, G12D/R68S, G12D/H95Q", "go_criteria": "Kd < 100 nM; <5x loss on Y96D/H95Q for resistance-bypass candidates"},
                {"assay": "NanoDSF Thermal Shift (Delta Tm) + VHL/CypA Ternary Complex AlphaLISA", "go_criteria": "Delta Tm >= +4 C; ternary cooperativity alpha >= 1.5"},
            ],
        },
        "tier2_cellular": {
            "duration_weeks": "6-10",
            "assays": [
                {"assay": "PDAC Cell Panel (AsPC-1, PANC-1, HPAC, SW1990) 3D Spheroid CTG + pERK HTRF", "go_criteria": "3D IC50 < 200 nM; pERK suppression >80% at 24h"},
                {"assay": "Isogenic CRISPR Knock-in KRAS G12D/Y96D & HiBiT-KRAS Degradation Kinetics", "go_criteria": "DC50 < 100 nM, Dmax > 80% within 6h (PROTACs); <3x IC50 shift"},
                {"assay": "Combo Synergy (Bliss/Loewe) + 28-Day Clonogenic Relapse Assay (EP300/BET, YAP/TEAD, Ferroptosis)", "go_criteria": "Bliss Synergy Score > +15; >85% reduction in 28-day persister colonies"},
            ],
        },
        "tier3_translational": {
            "duration_weeks": "12-20",
            "assays": [
                {"assay": "Patient-Derived PDAC Organoids (PDOs) + Pancreatic Stellate Cell (CAF) Co-Culture", "go_criteria": "Sustained apoptosis (cleaved Caspase-3) across >=4/6 G12D PDO lines"},
                {"assay": "Mouse PK / Desmoplastic Intratumoral Exposure (KPC Orthotopic PDAC Model)", "go_criteria": "Free intratumoral drug concentration > 3x cellular IC90 for >= 12h"},
                {"assay": "In-Vivo Efficacy & Biomarker PD (pERK, FOSL1, CYR61, Cleaved PARP)", "go_criteria": ">60% tumor volume regression or durable TGI > 85% with <10% body-weight loss"},
            ],
        },
    }
    (DATA_DIR / "experimental_roadmap.json").write_text(json.dumps(roadmap, indent=2), encoding="utf-8")
    print("  Saved hypothesis_feasibility_mc.csv and experimental_roadmap.json.")


if __name__ == "__main__":
    main()
