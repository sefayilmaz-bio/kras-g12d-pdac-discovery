# KRAS G12D–PDAC Computational Discovery & Research-Gap Repository

**Pankreas Kanseri (`PDAC`) İçin `KRAS G12D` Atomik Cep Biyofiziği, Canlı Klinik Boşluk (*White-Space*) Analizi, 4-Modaliteli Aday Molekül Taraması, Monte Carlo Fizibilite Olasılıkları ve Islak-Lab Yol Haritası**  
*(Reproducible Structural Bioinformatics, White-Space Mining, Candidate ADMET Profiling & Experimental Validation Roadmap for KRAS G12D Pancreatic Cancer)*

[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=for-the-badge&logo=python&logoColor=white)](run_all.py)
[![RCSB PDB](https://img.shields.io/badge/PDB_Structures-7RPZ_%7C_7T47_%7C_6GJ8_%7C_8TBK_%7C_8QU8-0F766E?style=for-the-badge)](data/structural_summary.json)
[![ClinicalTrials](https://img.shields.io/badge/ClinicalTrials.gov-103_Live_Trials-1D4ED8?style=for-the-badge)](data/clinical_trials_kras_g12d.csv)
[![Monte Carlo](https://img.shields.io/badge/Monte_Carlo-N%3D10%2C000-7C3AED?style=for-the-badge)](data/hypothesis_feasibility_mc.csv)

> 📖 **Tam Bilimsel Keşif Raporları / Full Scientific Discovery Dossiers:**  
> 🇹🇷 **[Türkçe Tam Rapor (`reports/REPORT_TR.md`)](reports/REPORT_TR.md)** · 🇬🇧 **[Full English Dossier (`reports/REPORT_EN.md`)](reports/REPORT_EN.md)**

---

## 🔬 Proje Ne Yapar? / What This Repository Does

Bu depo, henüz FDA onaylı spesifik hedefli ilacı bulunmayan **`KRAS G12D`-mutant pankreas kanseri (PDAC)** için tamamen tekrarlanabilir, canlı biyomedikal API'lere bağlı 5 aşamalı bir hesaplamalı keşif hattıdır:

1. **Gerçek 3B Kristal / Cryo-EM Cep Analizi (`scripts/01_structural_pocket_analysis.py`):** `RCSB PDB`'den 5 deneysel yapıyı (`7RPZ`, `7T47`, `6GJ8`, `8TBK`, `8QU8`) indirir; ağır-atom temaslarını (`≤ 4.5 Å`), `Asp12` tuz köprüsü mesafesini (`2.70 Å`), ikincil direnç mutasyonlarının (`Y96D`, `H95D`, `R68S`, `H95Q`, `Q99L`) yapısal $\Delta\Delta G$ etkisini, `MRTX1133` PROTAC çıkış vektör atomlarını (`C29`, `C30`, `C31`, `N06`) ve `VHL` ubikitinasyon lizinlerini (`LYS101` `7.89 Å`, `LYS88` `9.17 Å`) hesaplar.
2. **Canlı Klinik & Literatür Boşluk Madenciliği (`scripts/02_clinical_literature_whitespace.py`):** `ClinicalTrials.gov v2` (**103** canlı `KRAS G12D` çalışması) ve `Europe PMC` üzerinden 16 mekanistik kesişimi tarayarak **0 klinik çalışmalı gerçek araştırma boşluklarını** puanlar.
3. **4 Modalitede Canlı PubChem ADMET Taraması (`scripts/03_candidate_admet_screening.py`):** 19 gerçek molekül (`18`'i canlı PubChem PUG-REST'ten) için Lipinski Ro5, Veber ve bRo5 PROTAC/makrosiklus uygunluğunu çıkarır.
4. **Şeffaf Monte Carlo (`N = 10.000`) Olasılık Motoru (`scripts/04_monte_carlo_feasibility.py`):** 10 somut hipotez için hem **Preklinik (Organoid)** hem **Klinik Faz II+** tutma olasılıklarını (`%90 CI`) ve 3 kademeli ıslak-laboratuvar deney protokolünü üretir.
5. **Otomatik Vektör Grafikler & Çift Dilli Raporlar (`scripts/05_generate_figures_and_reports.py`):** 5 adet SVG bilimsel figür ile Türkçe ve İngilizce keşif raporlarını oluşturur.

---

## 📊 Temel Bulgular ve Görseller / Key Quantitative Findings

### 1. Direnç Mutasyonları Neden Switch-II'yi Çökertirken `6GJ8` & `8TBK`'yı Es Geçer?
![Fig 1](figures/fig1_pocket_contacts_and_resistance.svg)

### 2. Rasyonel PROTAC Tasarımı: `MRTX1133` Çıkış Vektörleri & `VHL` Ubikitinasyon Lizinleri
![Fig 2](figures/fig2_protac_exit_vectors.svg)

### 3. Yapılmamış / Az Çalışılmış Araştırma Boşlukları (*White-Space* Haritası)
![Fig 3](figures/fig3_whitespace_landscape.svg)

### 4. 4 Modalitede Canlı PubChem ADMET & Teslimat Uzayı
![Fig 4](figures/fig4_candidate_admet_space.svg)

### 5. 10 Somut Hipotezin Monte Carlo (`N = 10.000`) Başarı Olasılıkları
![Fig 5](figures/fig5_hypothesis_probabilities.svg)

| Sıra | ID | Araştırma Hipotezi | Modalite | Klinik Çalışma | White-Space | Preklinik Olasılık (%90 CI) | Klinik Faz II+ Olasılık (%90 CI) | Öncelik |
| :-: | :-: | :--- | :--- | :-: | :-: | :-: | :-: | :-: |
| 1 | **H3** | KRAS G12D(ON) Tri-Kompleks + YAP/TEAD (VT3989) Hippo Kaçış Blokajı | Synthetic-Lethal / Tri-Complex Combo | `0` | `68.8` | **87.3%** `[81.4%-92.3%]` | **28.9%** `[24.2%-33.6%]` | **74.6** |
| 2 | **H1** | KRAS G12D İnhibitörü + EP300/BET Epigenetik Direnç Kırma (Inobrodib / Pelabresib) | Epigenetic / Repurposing Combo | `0` | `69.8` | **83.5%** `[76.8%-89.3%]` | **28.8%** `[24.2%-33.1%]` | **73.3** |
| 3 | **H6** | KRAS G12D + Otofaji / Makropinositoz Blokajı (Hidroksiklorokin / ULK1 İnhibitörü) | Drug Repurposing / Metabolic Combo | `0` | `63.5` | **81.0%** `[73.6%-87.4%]` | **24.3%** `[20.6%-27.7%]` | **67.4** |
| 4 | **H9** | Kovalent Asp12 Elektrofilik Tri-Kompleks (Zoldonrasib Sınıfı) + Stromal FAK Blokajı | Tri-Complex + Microenvironment Combo | `2` | `44.7` | **83.6%** `[77.0%-89.3%]` | **26.8%** `[22.6%-30.9%]` | **64.5** |
| 5 | **H5** | KRAS G12D + Sistem xc- / Ferroptoz Duyarlılaştırma (Sulfasalazin Yeniden Konumlandırma) | Drug Repurposing (FDA) + Metabolic | `0` | `63.1` | **79.4%** `[72.0%-86.2%]` | **17.4%** `[14.2%-20.6%]` | **62.2** |
| 6 | **H2** | Switch-I/II Oluğu Çapalı (BI-2852 Bazlı) VHL-PROTAC: G12D/Y96D Çift-Mutant Yıkıcı | PROTAC Degrader (Novel Design) | `0` | `71.2` | **72.9%** `[65.3%-80.0%]` | **10.0%** `[7.9%-12.1%]` | **57.1** |
| 7 | **H8** | KRAS G12D + Pan-ERBB (Afatinib) / SHP2 (TNO155) Dikey Geri Bildirim Blokajı | Vertical RTK/MAPK Combo | `23` | `13.9` | **82.7%** `[75.7%-88.8%]` | **29.8%** `[24.8%-34.6%]` | **56.9** |
| 8 | **H7** | Oral Makrosiklik Peptit (LUNA18 Türevi) + Asp12 Katyonik Arjinin Kelepçesi | Cyclic Peptide / Macrocycle | `0` | `63.8` | **71.6%** `[63.8%-78.7%]` | **8.3%** `[6.7%-10.1%]` | **53.3** |
| 9 | **H4** | MRTX1133 Solvent-Açık Çıkış Vektörlü (PDB 7RPZ) Asp12-Seçici VHL PROTAC Optimizasyonu | PROTAC Degrader | `6` | `30.9` | **74.5%** `[66.2%-82.1%]` | **16.0%** `[13.0%-19.2%]` | **49.6** |
| 10 | **H10** | Tek Ajan Kovalent-Olmayan Switch-II Küçük Molekül Monoterapisi (Referans Baz) | Direct Small Molecule (Baseline) | `22` | `15.4` | **77.9%** `[69.0%-85.8%]` | **20.0%** `[16.5%-23.5%]` | **49.0** |

---

## ▶️ Tek Komutla Tekrarlanabilirlik / Reproducibility

```bash
pip install -r requirements.txt
python run_all.py
```

Tüm ham ve işlenmiş tablolar anında inceleme için `data/` altında saklanmıştır:
- `data/structural_summary.json` · `data/pocket_contacts.csv` · `data/resistance_vulnerability_matrix.csv` · `data/protac_exit_vectors_7rpz.csv`
- `data/clinical_trials_kras_g12d.csv` · `data/whitespace_matrix.csv` · `data/candidate_molecules_admet.csv`
- `data/hypothesis_feasibility_mc.csv` · `data/experimental_roadmap.json`

> ⚠️ *Not: Tüm olasılık yüzdeleri şeffaf in-silico önceliklendirme tahminleridir; ıslak laboratuvar (biyokimyasal, organoid ve in-vivo) doğrulaması gerektirir.*
