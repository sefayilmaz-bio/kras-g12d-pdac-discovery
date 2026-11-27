# Pancreatic Ductal Adenocarcinoma (`PDAC`) — `KRAS G12D` Computational Structural Analysis & Hypothesis-Prioritization Draft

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

| PDB | Doğrulanan Alel | Bağlanma Modu | Y96 | H95 | R68 | Q99 | Pos 12 | Y64 |
| :--- | :-: | :--- | :-: | :-: | :-: | :-: | :-: | :-: |
| [`7RPZ`](https://www.rcsb.org/structure/7RPZ) | **G12D** | Switch-II Pocket (OFF-state) | **`29`** (3.29 Å) | **`28`** (2.83 Å) | **`23`** (3.01 Å) | **`15`** (3.46 Å) | **`15`** (2.70 Å) | **`33`** (3.26 Å) |
| [`7T47`](https://www.rcsb.org/structure/7T47) | **G12D** | Switch-II Pocket (ON-state) | **`29`** (3.27 Å) | **`27`** (2.88 Å) | **`22`** (2.95 Å) | **`20`** (3.48 Å) | **`15`** (2.73 Å) | **`35`** (3.09 Å) |
| [`8QVU`](https://www.rcsb.org/structure/8QVU) | **G12D** | Switch-II PROTAC Ternary (G12D Crystal) | **`32`** (3.40 Å) | **`24`** (3.34 Å) | **`10`** (3.31 Å) | **`14`** (3.31 Å) | `0` (>4.5 Å) | **`33`** (3.25 Å) |
| [`8QU8`](https://www.rcsb.org/structure/8QU8) | **G12V** | Switch-II PROTAC (G12V Cryo-EM Ref) | **`26`** (3.41 Å) | **`17`** (2.86 Å) | **`13`** (3.43 Å) | **`27`** (2.79 Å) | `0` (>4.5 Å) | **`15`** (3.63 Å) |
| [`6GJ8`](https://www.rcsb.org/structure/6GJ8) | **G12D** | Switch-I/II Groove | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) |
| [`8TBK`](https://www.rcsb.org/structure/8TBK) | **G12C** | Tri-Complex Interface (G12C Proxy) | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) | **`40`** (3.40 Å) |

![Fig 2. MRTX1133 Solvent Exposure & True G12D VHL Lysines](../figures/fig2_protac_exit_vectors.svg)

- **Most solvent-exposed MRTX1133 atoms in `7RPZ` (`G12D`):** `C29` (`80.6/100`), `C30` (`77.2`), `C31` (`63.7`), `N06` (`57.9`).
- **Closest KRAS G12D surface lysines to `pVHL:EloC:EloB` in `8QVU`:** **`LYS101`** (`8.00 Å`), **`LYS165`** (`9.80 Å`), **`LYS128`** (`10.22 Å`), **`LYS104`** (`12.74 Å`), **`LYS16`** (`16.46 Å`).

---

## 3. Dual-Scope ClinicalTrials.gov v2 & PubMed Query Audit

![Fig 3. Dual-Scope ClinicalTrials.gov Query Audit](../figures/fig3_whitespace_landscape.svg)

| ID | Research Intersection | PubMed | Narrow `KRAS G12D` Trials | Broad `KRAS+PDAC` Trials | Sample NCTs | Query-Sparsity Index |
| :-: | :--- | :-: | :-: | :-: | :--- | :-: |
| `WS01` | G12D/Y96D & H95Q Double-Mutant Resistance Binders | `0` | `0` | **`0`** | `—` | `100.0` |
| `WS04` | Switch-I/II Groove-Anchored PROTAC Concept (BI-2852 Class) | `0` | `0` | **`0`** | `—` | `100.0` |
| `WS03` | KRAS G12D + YAP/TEAD Hippo Bypass Blockade in PDAC | `13` | `0` | **`0`** | `—` | `90.8` |
| `WS02` | KRAS G12D + BET / Acetylation Epigenetic Resistance Combo | `9` | `0` | **`1`** | `NCT02259114` | `90.4` |
| `WS07` | KRAS G12D + Ferroptosis / System xc- Sensitization | `14` | `0` | **`1`** | `NCT06048367` | `89.4` |
| `WS08` | Oral Macrocyclic Peptide RAS Inhibitors (LUNA18 Class) | `2` | `0` | **`10`** | `NCT06821542; NCT02707393; NCT02254967` | `85.2` |
| `WS06` | KRAS G12D + Autophagy / ULK1-2 (Note: Prior Mixed/Negative HCQ PDAC RCTs) | `33` | `0` | **`5`** | `NCT05630989; NCT04132505; NCT06229340` | `83.6` |
| `WS11` | KRAS G12D + SHP2 / SOS1 Nucleotide-Exchange Blockade | `11` | `0` | **`9`** | `NCT05288205; NCT04330664; NCT04975256` | `82.0` |
| `WS09` | KRAS G12D + Stromal CAF / FAK Desmoplasia Co-Targeting | `22` | `2` | **`4`** | `NCT03608631; NCT07020221` | `67.6` |
| `WS12` | KRAS G12D Targeted Protein Degraders (ASP3082 / ACBI3 Class) | `38` | `6` | **`2`** | `NCT07483983; NCT05382559; NCT07395024` | `51.5` |
| `WS05` | Covalent Asp12 Electrophile Tri-Complex (ON-State) | `4` | `6` | **`8`** | `NCT06162221; NCT06040541; NCT07777822` | `50.2` |
| `WS13` | KRAS G12D Tri-Complex ON-State Molecular Glues | `14` | `6` | **`11`** | `NCT06162221; NCT06040541; NCT07777822` | `45.0` |
| `WS15` | KRAS G12D + Standard Chemotherapy (mFOLFIRINOX / Gem-NabP) | `96` | `17` | **`17`** | `NCT07438106; NCT06179160; NCT07640295` | `28.2` |
| `WS16` | KRAS G12D Neoantigen TCR-T & mRNA Vaccines in PDAC | `32` | `21` | **`21`** | `NCT06690281; NCT06484556; NCT05631899` | `27.3` |
| `WS14` | Non-Covalent Switch-II Small Molecules (MRTX1133 / INCB161734) | `142` | `22` | **`20`** | `NCT07438106; NCT06385678; NCT07913360` | `25.6` |
| `WS10` | KRAS G12D + EGFR / Pan-ERBB Feedback Blockade | `14` | `23` | **`60`** | `NCT07644559; NCT06385678; NCT07913360` | `18.5` |

---

## 4. Live PubChem ADMET Profile & Cited Caveats

![Fig 4. Live PubChem Physicochemical Space](../figures/fig4_candidate_admet_space.svg)

| Molekül | Modalite | PubChem CID | MW (Da) | XLogP | TPSA (Å²) | PK Sınıfı | Kaynak (PMID/NCT) |
| :--- | :--- | :-: | :-: | :-: | :-: | :--- | :--- |
| **MRTX1133** | Direct Small Molecule | [156124857](https://pubchem.ncbi.nlm.nih.gov/compound/156124857) | 600.6 | 5.2 | 86.6 | bRo5 (Macrocycle / PROTAC Tractable) | `PMID 34889605` |
| **HRS-4642** | Direct Small Molecule | [171853615](https://pubchem.ncbi.nlm.nih.gov/compound/171853615) | 632.7 | 4.9 | 95.9 | bRo5 (Macrocycle / PROTAC Tractable) | `NCT05533463` |
| **BI-2852** | Switch-I/II Groove Probe | [138756246](https://pubchem.ncbi.nlm.nih.gov/compound/138756246) | 516.6 | 2.9 | 99.9 | Ro5 Oral Drug-Like | `PMID 31332011; 32047043` |
| **BI-2865** | Direct Small Molecule | [168268166](https://pubchem.ncbi.nlm.nih.gov/compound/168268166) | 465.6 | 4.1 | 155.0 | bRo5 (Macrocycle / PROTAC Tractable) | `PMID 37258666` |
| **Sotorasib (Ref G12C)** | Direct Small Molecule | [137278711](https://pubchem.ncbi.nlm.nih.gov/compound/137278711) | 560.6 | 4.0 | 102.0 | Ro5 Oral Drug-Like | `PMID 31666699` |
| **Adagrasib (Ref G12C)** | Direct Small Molecule | [138611145](https://pubchem.ncbi.nlm.nih.gov/compound/138611145) | 604.1 | 5.0 | 88.8 | Ro5 Oral Drug-Like | `PMID 32291279` |
| **RMC-7977** | Tri-Complex Molecular Glue | [164726623](https://pubchem.ncbi.nlm.nih.gov/compound/164726623) | 865.1 | 4.7 | 172.0 | bRo5 (Macrocycle / PROTAC Tractable) | `PMID 38589574` |
| **RMC-9805 (Zoldonrasib)** | Tri-Complex Molecular Glue | [168201327](https://pubchem.ncbi.nlm.nih.gov/compound/168201327) | 1168.4 | 7.2 | 160.0 | Challenging PK (IV / Liposomal / Chameleonic) | `NCT06040541` |
| **ACBI3** | PROTAC Degrader | [169449364](https://pubchem.ncbi.nlm.nih.gov/compound/169449364) | 1019.3 | 6.2 | 320.0 | Challenging PK (IV / Liposomal / Chameleonic) | `PMID 39298590` |
| **ASP3082 (Setidegrasib)** | PROTAC Degrader | [164875418](https://pubchem.ncbi.nlm.nih.gov/compound/164875418) | 1117.3 | 7.7 | 259.0 | Challenging PK (IV / Liposomal / Chameleonic) | `NCT05382559` |
| **LUNA18** | Cyclic Peptide / Macrocycle | [169422743](https://pubchem.ncbi.nlm.nih.gov/compound/169422743) | 1595.9 | 7.9 | 316.0 | Challenging PK (IV / Liposomal / Chameleonic) | `PMID 37463267` |
| **Inobrodib (CCS1477)** | Epigenetic / Resistance Combo | [134457551](https://pubchem.ncbi.nlm.nih.gov/compound/134457551) | 534.6 | 4.9 | 73.4 | Ro5 Oral Drug-Like | `NCT03568656` |
| **Pelabresib (CPI-0610)** | Epigenetic / Resistance Combo | [57389999](https://pubchem.ncbi.nlm.nih.gov/compound/57389999) | 365.8 | 3.0 | 81.5 | Ro5 Oral Drug-Like | `PMID 41527355` |
| **VT3989** | Synthetic-Lethal Combo | [155214091](https://pubchem.ncbi.nlm.nih.gov/compound/155214091) | 389.4 | 4.6 | 58.6 | Ro5 Oral Drug-Like | `NCT04665206` |
| **TNO155** | Vertical MAPK Combo | [118238370](https://pubchem.ncbi.nlm.nih.gov/compound/118238370) | 421.9 | 1.3 | 155.0 | bRo5 (Macrocycle / PROTAC Tractable) | `NCT04330664` |
| **BI-1701963** | Vertical MAPK Combo | Lit. | 456.0 | 3.4 | 84.0 | Ro5 Oral Drug-Like | `NCT04111458` |
| **Afatinib** | Drug Repurposing (FDA) | [10184653](https://pubchem.ncbi.nlm.nih.gov/compound/10184653) | 485.9 | 3.6 | 88.6 | Ro5 Oral Drug-Like | `PMID 38975874` |
| **Hydroxychloroquine** | Drug Repurposing (Cautionary) | [3652](https://pubchem.ncbi.nlm.nih.gov/compound/3652) | 335.9 | 3.6 | 48.4 | Ro5 Oral Drug-Like | `PMID 31120501; 32156749` |
| **Sulfasalazine** | Drug Repurposing (Preclinical) | [5339](https://pubchem.ncbi.nlm.nih.gov/compound/5339) | 398.4 | -0.7 | 150.0 | bRo5 (Macrocycle / PROTAC Tractable) | `PMID 32241947` |

---

## 5. Assumption-Based Hypothesis Prioritization Rubric (NOT Clinical Probability)

![Fig 5. Heuristic Hypothesis Prioritization Rubric & Weight Sensitivity](../figures/fig5_hypothesis_probabilities.svg)

| Rank | ID | Hypothesis | Rubric Score (0–100 · Assumption-Based)* | Weight Sensitivity | Narrow G12D / Broad PDAC Trials | Verified Refs (PMID/NCT) |
| :-: | :-: | :--- | :-: | :-: | :-: | :--- |
| 1 | **H1** | KRAS G12D Inhibitor + BET Inhibition (Pelabresib) for Epigenetic Resistance | **83.9** | `[82.8-85.1]` | `0` / `1` | `PMID 41527355 (Principe 2026); PMID 41379561 (Chen 2026)` |
| 2 | **H2** | KRAS G12D(ON) Tri-Complex + YAP/TEAD (VT3989) Hippo-Bypass Blockade | **80.6** | `[77.8-83.0]` | `0` / `0` | `PMID 38589574 (Holderfield 2024); PMID 38975874 (Dilly 2024)` |
| 3 | **H4** | KRAS G12D + Selective ULK1/2 Blockade (Avoiding Prior Negative HCQ-Chemo Pattern) | **76.1** | `[74.8-77.6]` | `0` / `5` | `PMID 39879317 (Li 2025); CAUTION: PMID 31120501 (Karasic 2019 negative HCQ RCT)` |
| 4 | **H6** | Covalent Asp12 Tri-Complex + Stromal FAK (Defactinib) Co-Targeting | **72.8** | `[71.0-74.5]` | `2` / `4` | `PMID 38294344 (Kumarasamy 2024); NCT06040541` |
| 5 | **H7** | KRAS G12D + Ferroptosis Sensitization (Noting Sulfasalazine Systemic PK Limits) | **72.6** | `[68.6-76.3]` | `0` / `1` | `PMID 32241947 (Badgley 2020 Science — cysteine depletion in PDAC)` |
| 6 | **H3** | KRAS G12D + Pan-ERBB (Afatinib) or SHP2 (TNO155) Vertical Feedback Blockade | **70.2** | `[63.8-75.9]` | `23` / `60` | `PMID 38975874 (Dilly 2024); PMID 37831007 (Wei 2024)` |
| 7 | **H8** | Switch-I/II Groove (BI-2852-Class) VHL-PROTAC — Early High-Risk Concept | **65.9** | `[60.6-71.4]` | `0` / `0` | `PMID 31332011 (Kessler 2019); CAVEAT: PMID 32047043 (Tran 2020 dimer artifact)` |
| 8 | **H10** | Single-Agent Switch-II Small Molecule Monotherapy (Comparator Baseline) | **64.2** | `[58.0-70.5]` | `22` / `20` | `PMID 34889605; PMID 38975874` |
| 9 | **H9** | Oral Macrocyclic Peptide (LUNA18-Class) Engineered for Asp12 Selectivity (High Risk) | **63.0** | `[57.6-68.0]` | `0` / `10` | `PMID 37463267 (Tanada 2023 JACS)` |
| 10 | **H5** | Next-Gen G12D VHL PROTAC Guided by PDB 8QVU (G12D) & 7RPZ C29/C30 Exit Vectors | **62.4** | `[58.2-66.6]` | `6` / `2` | `PMID 39298590 (Popow 2024; PDB 8QVU/8QU8); PMID 34889605 (PDB 7RPZ)` |

---

## 6. Three-Tier Wet-Lab Experimental Validation Draft

### Tier 1 — Biochemical & Biophysical (`4-8 Weeks`)
- **KRAS G12D (GDP & GppCp) vs WT-KRAS TR-FRET Binding & SOS1-Exchange** → *Go Gate:* `IC50 < 50 nM on G12D; >50x selectivity vs WT KRAS`
- **SPR (Biacore) Kinetics on G12D, G12D/Y96D, G12D/R68S, G12D/H95Q, G12D/Y64A** → *Go Gate:* `Directly measure experimental fold-change in Kd (including allosteric mutants)`
- **NanoDSF Thermal Shift + VHL/CypA Ternary Complex AlphaLISA + Native MS Monomer/Dimer Check** → *Go Gate:* `Ternary cooperativity alpha >= 1.5; confirm absence of BI-2852-like dimer artifacts`

### Tier 2 — PDAC Cellular & Isogenic Resistance (`6-10 Weeks`)
- **PDAC Cell Panel (AsPC-1, PANC-1, HPAC, SW1990) 3D Spheroid CTG + pERK HTRF** → *Go Gate:* `3D IC50 < 200 nM; pERK suppression >80% at 24h`
- **Isogenic CRISPR Knock-in KRAS G12D/Y96D & HiBiT-KRAS Degradation Kinetics** → *Go Gate:* `DC50 < 100 nM, Dmax > 80% within 6h (PROTACs)`
- **Combo Synergy (Bliss/Loewe) + 28-Day Clonogenic Relapse Assay (BET, YAP/TEAD, ULK1/2)** → *Go Gate:* `Bliss Synergy > +15; >80% reduction in 28-day persister colonies`

### Tier 3 — Patient-Derived Organoids (PDOs) & Orthotopic KPC (`12-20 Weeks`)
- **Patient-Derived PDAC Organoids (PDOs) + Pancreatic Stellate Cell (CAF) Co-Culture** → *Go Gate:* `Sustained apoptosis across >=4/6 G12D PDO lines`
- **Mouse PK / Desmoplastic Intratumoral Exposure (KPC Orthotopic PDAC Model)** → *Go Gate:* `Free intratumoral drug concentration > 3x cellular IC90 for >= 12h`
- **In-Vivo Efficacy & Biomarker PD (pERK, MYC, CYR61, Cleaved PARP) + Tolerability** → *Go Gate:* `Durable TGI > 85% with acceptable hematologic/GI safety margin`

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
