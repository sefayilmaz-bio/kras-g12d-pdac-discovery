# Pancreatic Ductal Adenocarcinoma (PDAC) — `KRAS G12D` Computational Structural Bioinformatics, White-Space Mining & Therapeutic Discovery Dossier

> ⚠️ **Scientific Responsibility & Methodological Scope:** This research dossier and reproducible Python repository synthesize live experimental crystal/cryo-EM structures (`RCSB PDB`), live clinical trial registries (`ClinicalTrials.gov v2`), peer-reviewed literature counts (`Europe PMC`), and physicochemical compound profiles (`PubChem PUG-REST`) for **in-silico hypothesis generation and prioritization**. Reported percentages (`P_preclinical %` and `P_clinical %`) are transparent Monte Carlo (`N = 10,000`) feasibility estimates calibrated against historical oncology translation rates — NOT medical advice or clinical efficacy guarantees. Every candidate hypothesis requires wet-lab validation.

---

## 1. Executive Summary

Pancreatic ductal adenocarcinoma (PDAC) carries a ~13% 5-year survival rate and is driven by oncogenic `KRAS` mutations in ~90% of patients, with **`KRAS G12D`** representing the single most prevalent allele (~40% of PDAC). Unlike `KRAS G12C` (drugged covalently by Sotorasib and Adagrasib), `KRAS G12D` lacks a nucleophilic cysteine and still has **no FDA-approved allele-specific therapy**.

Through 5 reproducible Python modules, this study quantitatively answers four translational questions:
1. **Atomic Pocket Mechanics:** Parsed 5 experimental PDB/cryo-EM structures (`7RPZ`, `7T47`, `6GJ8`, `8TBK`, `8QU8`) to map heavy-atom contacts (`≤ 4.5 Å`), quantify Switch-II resistance mutation losses (`Y96D`, `H95D`, `R68S`, `H95Q`, `Q99L`), and pinpoint solvent-exposed PROTAC exit vectors & VHL ubiquitination lysines.
2. **Quantitative White-Space Mining:** Queried live `ClinicalTrials.gov v2` (**103** total `KRAS G12D` trials; **84** PDAC/solid-tumor relevant) and `Europe PMC` across 16 mechanistic intersections to identify clinically unexplored (`0`-trial) research gaps.
3. **4-Modality Candidate Profiling:** Screened 19 real molecules (`18` fetched live from PubChem PUG-REST) spanning direct Switch-II/Switch-I-II binders, PROTACs & molecular glues, oral macrocycles, and epigenetic/repurposing combination partners.
4. **Probabilistic Prioritization & Wet-Lab Roadmap:** Ran `N = 10,000` Monte Carlo simulations per hypothesis across 10 concrete research proposals, pairing realistic preclinical & clinical Phase II+ probability intervals (`90% CI`) with an actionable 3-tier experimental Go/No-Go roadmap.

---

## 2. Structural Biophysics of `KRAS G12D` Across 5 Orthogonal Binding Modes

- **`7RPZ` (1.3 Å, GDP/OFF + MRTX1133 `6IC`):** `23` contacting residues / `299` heavy-atom contacts; tight **`2.7 Å`** salt bridge between piperazine `N05` and mutant `Asp12`.
- **`7T47` (1.27 Å, GppCp/ON + MRTX1133 `6IC`):** `22` residues / `309` contacts; preserves **`2.73 Å`** `Asp12` salt bridge in the active GTP-bound state.
- **`6GJ8` (1.65 Å, GppCp/ON + BI-2852 `F0K`):** Targets the orthogonal **Switch-I/II Groove** (`GLU37 2.57 Å`, `SER39 2.71 Å`, `ASP54 2.75 Å`, `THR74 3.47 Å`), completely avoiding `Y96`, `R68`, `H95`, and `Q99`.
- **`8TBK` (1.26 Å, RMC-7977 `ZNI` + CypA Tri-Complex):** Engages Switch-I effector residues (`THR35 3.37 Å`, `ILE36 3.38 Å`, `GLN61 3.38 Å`, `TYR64 3.40 Å`) cooperatively with `70` Cyclophilin A atoms.
- **`8QU8` (3.5 Å cryo-EM, ACBI3 PROTAC `WYL` + VHL/Cul2):** Proves VHL-mediated ubiquitination geometry (`LYS101` at `7.89 Å` and `LYS88` at `9.17 Å` from the VHL/Cul2 complex), while revealing that Switch-II-anchored first-generation PROTACs remain structurally vulnerable to `Y96D` (`~70×` loss) and `Q99L` (`~65×` loss)!

![Fig 1. Structural Resistance Vulnerability Across 5 KRAS Binding Modes](../figures/fig1_pocket_contacts_and_resistance.svg)

| PDB Yapısı | Bağlanma Cebi | Y96D | H95D | R68S | H95Q | Q99L | D12V |
| :--- | :--- | :-: | :-: | :-: | :-: | :-: | :-: |
| `7RPZ` | Switch-II OFF (MRTX1133) | 🔴 +2.40 (`48.9×`) | 🔴 +2.55 (`63.0×`) | 🟠 +1.63 (`14.1×`) | 🟠 +1.37 (`9.2×`) | 🟠 +0.91 (`4.4×`) | 🔴 +2.52 (`59.5×`) |
| `7T47` | Switch-II ON (MRTX1133) | 🔴 +2.37 (`46.9×`) | 🔴 +2.37 (`46.7×`) | 🟠 +1.60 (`13.5×`) | 🟠 +1.27 (`7.8×`) | 🟠 +1.05 (`5.5×`) | 🔴 +2.43 (`52.1×`) |
| `8QU8` | VHL PROTAC (ACBI3) | 🔴 +2.62 (`70.1×`) | 🔴 +2.25 (`38.4×`) | 🟠 +1.07 (`5.7×`) | 🟠 +1.20 (`7.0×`) | 🔴 +2.58 (`65.4×`) | 🟢 +0.05 (`1.1×`) |
| `6GJ8` | Switch-I/II Groove (BI-2852) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) |
| `8TBK` | CypA Tri-Complex (RMC-7977) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) |

![Fig 2. MRTX1133 PROTAC Exit Vectors & VHL Surface Lysine Reach](../figures/fig2_protac_exit_vectors.svg)

**Optimal MRTX1133 (`7RPZ`) Solvent-Exposed PROTAC Exit Vectors:**
- Top linker attachment atoms: **`C29`** (score `80.6/100`, only `5` protein atoms `< 6 Å`), **`C30`** (`77.2`), **`C31`** (`63.7`), and **`N06`** (`57.9`).
- Buried/essential core atoms (`N05`, `O02`, `F23`, `C17`, `C18`) must remain unmodified to preserve `Asp12` electrostatic recognition.

---

## 3. Live Clinical Landscape & Quantitative White-Space Map

![Fig 3. Live ClinicalTrials.gov vs Europe PMC White-Space Map](../figures/fig3_whitespace_landscape.svg)

| ID | Research Intersection | Modality Family | Europe PMC Papers | ClinicalTrials.gov | White-Space Score | Gap Tier |
| :-: | :--- | :--- | :-: | :-: | :-: | :--- |
| `WS01` | G12D/Y96D & H95Q Double-Mutant Resistance Binders | Switch-I/II & Tri-Complex | `123` | **`0`** | **73.7** | Emerging Frontier (Underexplored) |
| `WS04` | Switch-I/II Groove-Anchored KRAS G12D PROTAC Degrader | PROTAC / Degrader | `32` | **`0`** | **71.2** | True White-Space (Unexplored Clinically) |
| `WS02` | KRAS G12D + EP300 / BET Epigenetic Reprogramming Combo | Epigenetic Combo / Repurposing | `281` | **`0`** | **69.8** | Emerging Frontier (Underexplored) |
| `WS03` | KRAS G12D + YAP/TEAD Hippo Bypass Blockade in PDAC | Synthetic-Lethal Combo | `341` | **`0`** | **68.8** | Emerging Frontier (Underexplored) |
| `WS11` | KRAS G12D + SHP2 / SOS1 Nucleotide-Exchange Blockade | Vertical MAPK Combo | `509` | **`0`** | **65.2** | Emerging Frontier (Underexplored) |
| `WS08` | Oral Macrocyclic Peptide KRAS G12D Inhibitors (bRo5) | Cyclic Peptide / Macrocycle | `110` | **`0`** | **63.8** | Emerging Frontier (Underexplored) |
| `WS06` | KRAS G12D + Autophagy / ULK1-2 Inhibition in PDAC | Drug Repurposing / Combo | `994` | **`0`** | **63.5** | Emerging Frontier (Underexplored) |
| `WS07` | KRAS G12D + Ferroptosis / System xc- Sensitization | Metabolic / Repurposing | `448` | **`0`** | **63.1** | Emerging Frontier (Underexplored) |
| `WS09` | KRAS G12D + Stromal CAF / FAK Desmoplasia Co-Targeting | Microenvironment Combo | `1616` | **`2`** | **44.7** | Active Early Clinical Space |
| `WS05` | Covalent Asp12 Electrophile Warhead Optimization (ON-State) | Covalent / Tri-Complex | `203` | **`6`** | **31.6** | Active Early Clinical Space |
| `WS13` | KRAS G12D Tri-Complex ON-State Molecular Glues | Tri-Complex / Molecular Glue | `326` | **`6`** | **31.5** | Active Early Clinical Space |
| `WS12` | KRAS G12D Targeted Protein Degraders (PROTAC / VHL / CRBN) | PROTAC / Degrader | `374` | **`6`** | **30.9** | Active Early Clinical Space |
| `WS14` | Non-Covalent Switch-II Small Molecules (MRTX1133 / INCB161734) | Direct Small Molecule | `603` | **`22`** | **15.4** | Crowded / Mature Clinical Space |
| `WS10` | KRAS G12D + EGFR / Pan-ERBB Feedback Blockade | Vertical RTK Combo | `1774` | **`23`** | **13.9** | Crowded / Mature Clinical Space |
| `WS15` | KRAS G12D + Standard Chemotherapy (mFOLFIRINOX / Gem-NabP) | Chemo Backbone Combo | `1488` | **`17`** | **13.9** | Crowded / Mature Clinical Space |
| `WS16` | KRAS G12D Neoantigen TCR-T & mRNA Vaccines in PDAC | Immunotherapy / Vaccine | `1147` | **`21`** | **13.7** | Crowded / Mature Clinical Space |

---

## 4. 4-Modality Candidate ADMET Landscape (`PubChem PUG-REST`)

![Fig 4. Live PubChem Physicochemical & Delivery Space](../figures/fig4_candidate_admet_space.svg)

| Molekül / Molecule | Modalite | Hedef Cep | PubChem CID | MW (Da) | XLogP | TPSA (Å²) | Ro5 İhlal | PK / Teslimat Sınıfı |
| :--- | :--- | :--- | :-: | :-: | :-: | :-: | :-: | :--- |
| **MRTX1133** | Direct Small Molecule | KRAS G12D Switch-II (OFF/ON) | [156124857](https://pubchem.ncbi.nlm.nih.gov/compound/156124857) | 600.6 | 5.2 | 86.6 | 3 | bRo5 (Macrocycle / PROTAC Tractable) |
| **HRS-4642** | Direct Small Molecule | KRAS G12D Switch-II | [171853615](https://pubchem.ncbi.nlm.nih.gov/compound/171853615) | 632.7 | 4.9 | 95.9 | 2 | bRo5 (Macrocycle / PROTAC Tractable) |
| **BI-2852** | Switch-I/II Groove Binder | KRAS Switch-I/II Groove (6GJ8) | [138756246](https://pubchem.ncbi.nlm.nih.gov/compound/138756246) | 516.6 | 2.9 | 99.9 | 1 | Ro5 Oral Drug-Like |
| **BI-2865** | Direct Small Molecule | Pan-KRAS Switch-II (OFF) | [168268166](https://pubchem.ncbi.nlm.nih.gov/compound/168268166) | 465.6 | 4.1 | 155.0 | 0 | bRo5 (Macrocycle / PROTAC Tractable) |
| **Sotorasib (Ref G12C)** | Direct Small Molecule | KRAS G12C Switch-II (Ref) | [137278711](https://pubchem.ncbi.nlm.nih.gov/compound/137278711) | 560.6 | 4.0 | 102.0 | 1 | Ro5 Oral Drug-Like |
| **Adagrasib (Ref G12C)** | Direct Small Molecule | KRAS G12C Switch-II (Ref) | [138611145](https://pubchem.ncbi.nlm.nih.gov/compound/138611145) | 604.1 | 5.0 | 88.8 | 1 | Ro5 Oral Drug-Like |
| **RMC-7977** | Tri-Complex Molecular Glue | RAS(ON) + CypA Interface (8TBK) | [164726623](https://pubchem.ncbi.nlm.nih.gov/compound/164726623) | 865.1 | 4.7 | 172.0 | 2 | bRo5 (Macrocycle / PROTAC Tractable) |
| **RMC-9805 (Zoldonrasib)** | Tri-Complex Molecular Glue | KRAS G12D(ON) Covalent Asp12 + CypA | [168201327](https://pubchem.ncbi.nlm.nih.gov/compound/168201327) | 1168.4 | 7.2 | 160.0 | 3 | Challenging PK (IV / Liposomal / Chameleonic) |
| **ACBI3** | PROTAC Degrader | KRAS + VHL Ternary Complex (8QU8) | [169449364](https://pubchem.ncbi.nlm.nih.gov/compound/169449364) | 1019.3 | 6.2 | 320.0 | 3 | Challenging PK (IV / Liposomal / Chameleonic) |
| **ASP3082 (Setidegrasib)** | PROTAC Degrader | KRAS G12D + E3 Ligase | [164875418](https://pubchem.ncbi.nlm.nih.gov/compound/164875418) | 1117.3 | 7.7 | 259.0 | 3 | Challenging PK (IV / Liposomal / Chameleonic) |
| **LUNA18** | Cyclic Peptide / Macrocycle | RAS-GEF / Switch-I-II Interface | [169422743](https://pubchem.ncbi.nlm.nih.gov/compound/169422743) | 1595.9 | 7.9 | 316.0 | 3 | Challenging PK (IV / Liposomal / Chameleonic) |
| **Inobrodib (CCS1477)** | Epigenetic / Resistance Combo | p300 / CBP Bromodomain | [134457551](https://pubchem.ncbi.nlm.nih.gov/compound/134457551) | 534.6 | 4.9 | 73.4 | 1 | Ro5 Oral Drug-Like |
| **Pelabresib (CPI-0610)** | Epigenetic / Resistance Combo | BET / BRD4 Bromodomain | [57389999](https://pubchem.ncbi.nlm.nih.gov/compound/57389999) | 365.8 | 3.0 | 81.5 | 0 | Ro5 Oral Drug-Like |
| **VT3989** | Synthetic-Lethal Combo | TEAD Autopalmitoylation Pocket | [155214091](https://pubchem.ncbi.nlm.nih.gov/compound/155214091) | 389.4 | 4.6 | 58.6 | 0 | Ro5 Oral Drug-Like |
| **TNO155** | Vertical MAPK Combo | SHP2 Allosteric Tunnel | [118238370](https://pubchem.ncbi.nlm.nih.gov/compound/118238370) | 421.9 | 1.3 | 155.0 | 0 | bRo5 (Macrocycle / PROTAC Tractable) |
| **BI-1701963** | Vertical MAPK Combo | SOS1 Catalytic Pocket | Lit. | 456.0 | 3.4 | 84.0 | 0 | Ro5 Oral Drug-Like |
| **Afatinib** | Drug Repurposing (FDA) | Pan-ERBB (EGFR/HER2/HER4) | [10184653](https://pubchem.ncbi.nlm.nih.gov/compound/10184653) | 485.9 | 3.6 | 88.6 | 0 | Ro5 Oral Drug-Like |
| **Hydroxychloroquine** | Drug Repurposing (FDA) | Lysosomal Autophagy Flux | [3652](https://pubchem.ncbi.nlm.nih.gov/compound/3652) | 335.9 | 3.6 | 48.4 | 0 | Ro5 Oral Drug-Like |
| **Sulfasalazine** | Drug Repurposing (FDA) | System xc- (SLC7A11) | [5339](https://pubchem.ncbi.nlm.nih.gov/compound/5339) | 398.4 | -0.7 | 150.0 | 0 | bRo5 (Macrocycle / PROTAC Tractable) |

---

## 5. Ranked Research Hypotheses — Monte Carlo (`N = 10,000`) Feasibility Probabilities

![Fig 5. Monte Carlo Preclinical vs Clinical Feasibility Forest Plot](../figures/fig5_hypothesis_probabilities.svg)

| Rank | ID | Research Hypothesis | Modality | Active Trials | White-Space | Preclinical Prob (90% CI) | Clinical Phase II+ Prob (90% CI) | Priority |
| :-: | :-: | :--- | :--- | :-: | :-: | :-: | :-: | :-: |
| 1 | **H3** | KRAS G12D(ON) Tri-Complex + YAP/TEAD (VT3989) Hippo-Bypass Blockade | Synthetic-Lethal / Tri-Complex Combo | `0` | `68.8` | **87.3%** `[81.4%-92.3%]` | **28.9%** `[24.2%-33.6%]` | **74.6** |
| 2 | **H1** | KRAS G12D Inhibitor + EP300/BET Epigenetic Reprogramming Blockade | Epigenetic / Repurposing Combo | `0` | `69.8` | **83.5%** `[76.8%-89.3%]` | **28.8%** `[24.2%-33.1%]` | **73.3** |
| 3 | **H6** | KRAS G12D Inhibition + Protective Autophagy / ULK1 Blockade | Drug Repurposing / Metabolic Combo | `0` | `63.5` | **81.0%** `[73.6%-87.4%]` | **24.3%** `[20.6%-27.7%]` | **67.4** |
| 4 | **H9** | Covalent Asp12 Tri-Complex (ON-State) + Stromal FAK Desmoplasia Co-Targeting | Tri-Complex + Microenvironment Combo | `2` | `44.7` | **83.6%** `[77.0%-89.3%]` | **26.8%** `[22.6%-30.9%]` | **64.5** |
| 5 | **H5** | KRAS G12D Blockade + Ferroptosis / System xc- Sensitization (Sulfasalazine Repurposing) | Drug Repurposing (FDA) + Metabolic | `0` | `63.1` | **79.4%** `[72.0%-86.2%]` | **17.4%** `[14.2%-20.6%]` | **62.2** |
| 6 | **H2** | Switch-I/II Groove-Anchored (BI-2852-Class) VHL-PROTAC for G12D/Y96D Double Mutants | PROTAC Degrader (Novel Design) | `0` | `71.2` | **72.9%** `[65.3%-80.0%]` | **10.0%** `[7.9%-12.1%]` | **57.1** |
| 7 | **H8** | KRAS G12D + Pan-ERBB (Afatinib) or SHP2 (TNO155) Vertical Feedback Blockade | Vertical RTK/MAPK Combo | `23` | `13.9` | **82.7%** `[75.7%-88.8%]` | **29.8%** `[24.8%-34.6%]` | **56.9** |
| 8 | **H7** | Oral Macrocyclic Peptide (LUNA18-Class) with Asp12 Cationic Arg-Clamp | Cyclic Peptide / Macrocycle | `0` | `63.8` | **71.6%** `[63.8%-78.7%]` | **8.3%** `[6.7%-10.1%]` | **53.3** |
| 9 | **H4** | Solvent-Exposed Exit-Vector (PDB 7RPZ) Asp12-Selective VHL PROTAC Optimization | PROTAC Degrader | `6` | `30.9` | **74.5%** `[66.2%-82.1%]` | **16.0%** `[13.0%-19.2%]` | **49.6** |
| 10 | **H10** | Single-Agent Non-Covalent Switch-II Small Molecule Monotherapy (Baseline Reference) | Direct Small Molecule (Baseline) | `22` | `15.4` | **77.9%** `[69.0%-85.8%]` | **20.0%** `[16.5%-23.5%]` | **49.0** |

---

## 6. Three-Tier Wet-Lab Experimental Validation Roadmap

### Tier 1 — Biochemical & Biophysical Confirmation (`4-8 Weeks`)
- **KRAS G12D (GDP & GppCp) vs WT-KRAS TR-FRET Binding & SOS1-Exchange** → *Go Gate:* `IC50 < 50 nM on G12D; >50x selectivity vs WT KRAS`
- **SPR (Biacore) Kinetics on G12D, G12D/Y96D, G12D/R68S, G12D/H95Q** → *Go Gate:* `Kd < 100 nM; <5x loss on Y96D/H95Q for resistance-bypass candidates`
- **NanoDSF Thermal Shift (Delta Tm) + VHL/CypA Ternary Complex AlphaLISA** → *Go Gate:* `Delta Tm >= +4 C; ternary cooperativity alpha >= 1.5`

### Tier 2 — PDAC Cellular Panel, Isogenic Resistance & Synergy (`6-10 Weeks`)
- **PDAC Cell Panel (AsPC-1, PANC-1, HPAC, SW1990) 3D Spheroid CTG + pERK HTRF** → *Go Gate:* `3D IC50 < 200 nM; pERK suppression >80% at 24h`
- **Isogenic CRISPR Knock-in KRAS G12D/Y96D & HiBiT-KRAS Degradation Kinetics** → *Go Gate:* `DC50 < 100 nM, Dmax > 80% within 6h (PROTACs); <3x IC50 shift`
- **Combo Synergy (Bliss/Loewe) + 28-Day Clonogenic Relapse Assay (EP300/BET, YAP/TEAD, Ferroptosis)** → *Go Gate:* `Bliss Synergy Score > +15; >85% reduction in 28-day persister colonies`

### Tier 3 — Patient-Derived PDAC Organoids (PDOs) & Orthotopic KPC In-Vivo Model (`12-20 Weeks`)
- **Patient-Derived PDAC Organoids (PDOs) + Pancreatic Stellate Cell (CAF) Co-Culture** → *Go Gate:* `Sustained apoptosis (cleaved Caspase-3) across >=4/6 G12D PDO lines`
- **Mouse PK / Desmoplastic Intratumoral Exposure (KPC Orthotopic PDAC Model)** → *Go Gate:* `Free intratumoral drug concentration > 3x cellular IC90 for >= 12h`
- **In-Vivo Efficacy & Biomarker PD (pERK, FOSL1, CYR61, Cleaved PARP)** → *Go Gate:* `>60% tumor volume regression or durable TGI > 85% with <10% body-weight loss`

---

## 7. Key Literature & Live Data Sources

1. Wang X. et al. *J. Med. Chem.* 2022 — MRTX1133 KRAS G12D discovery (`PDB: 7RPZ`, `7T47`).
2. Kessler D. et al. *PNAS* 2019 — BI-2852 Switch-I/II pocket (`PDB: 6GJ8`).
3. Holderfield M. et al. *Nature* 2024 — RMC-7977 RAS(ON) Tri-Complex (`PDB: 8TBK`).
4. Popow J. et al. *Science* 2024 — ACBI3 VHL pan-KRAS PROTAC (`PDB: 8QU8`).
5. Tanada M. et al. *JACS* 2023 — LUNA18 orally bioavailable macrocyclic RAS peptide.
6. Live Databases Queried: `RCSB PDB`, `ClinicalTrials.gov REST API v2`, `Europe PMC REST API`, `NIH PubChem PUG-REST`.
