# KRAS G12D–PDAC Hesaplamalı Yapı Analizi ve Hipotez Önceliklendirme Taslağı

*(Reproducible Python Structural Geometry, Dual-Scope Trial Audit, PubChem ADMET & Assumption-Based Hypothesis-Prioritization Draft for KRAS G12D Pancreatic Cancer)*

[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=for-the-badge&logo=python&logoColor=white)](run_all.py)
[![Verified PDBs](https://img.shields.io/badge/PDBs-7RPZ_%7C_7T47_%7C_8QVU_%7C_6GJ8_(G12D)-0F766E?style=for-the-badge)](data/structural_summary.json)
[![ClinicalTrials](https://img.shields.io/badge/ClinicalTrials.gov-103_G12D_Trials-1D4ED8?style=for-the-badge)](data/clinical_trials_kras_g12d.csv)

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

| Sıra | ID | Hipotez | Rubrik Skoru (0–100 · Varsayım Bazlı)* | Ağırlık Duyarlılığı | Dar G12D / Geniş PDAC Çalışma | Kaynaklar (PMID/NCT) |
| :-: | :-: | :--- | :-: | :-: | :-: | :--- |
| 1 | **H1** | KRAS G12D İnhibitörü + BET İnhibisyonu (Pelabresib) Epigenetik Direnç Kırma | **83.9** | `[82.8-85.1]` | `0` / `1` | `PMID 41527355 (Principe 2026); PMID 41379561 (Chen 2026)` |
| 2 | **H2** | KRAS G12D(ON) Tri-Kompleks + YAP/TEAD (VT3989) Hippo Kaçış Blokajı | **80.6** | `[77.8-83.0]` | `0` / `0` | `PMID 38589574 (Holderfield 2024); PMID 38975874 (Dilly 2024)` |
| 3 | **H4** | KRAS G12D + Seçici ULK1/2 Otofaji/Makropinositoz Blokajı (HCQ Yerine DCC-3116) | **76.1** | `[74.8-77.6]` | `0` / `5` | `PMID 39879317 (Li 2025); CAUTION: PMID 31120501 (Karasic 2019 negative HCQ RCT)` |
| 4 | **H6** | Kovalent Asp12 Tri-Kompleks + Stromal FAK (Defactinib) Desmoplazi Eş-Hedefleme | **72.8** | `[71.0-74.5]` | `2` / `4` | `PMID 38294344 (Kumarasamy 2024); NCT06040541` |
| 5 | **H7** | KRAS G12D + Ferroptoz Duyarlılaştırma (Yeni Nesil SLC7A11/GPX4 — Sulfasalazin PK Kısıtı) | **72.6** | `[68.6-76.3]` | `0` / `1` | `PMID 32241947 (Badgley 2020 Science — cysteine depletion in PDAC)` |
| 6 | **H3** | KRAS G12D + Pan-ERBB (Afatinib) / SHP2 (TNO155) Dikey Geri Bildirim Blokajı | **70.2** | `[63.8-75.9]` | `23` / `60` | `PMID 38975874 (Dilly 2024); PMID 37831007 (Wei 2024)` |
| 7 | **H8** | Switch-I/II Oluğu (BI-2852 Sınıfı) Çapalı VHL-PROTAC — Erken Kavram Tasarımı (Yüksek Risk) | **65.9** | `[60.6-71.4]` | `0` / `0` | `PMID 31332011 (Kessler 2019); CAVEAT: PMID 32047043 (Tran 2020 dimer artifact)` |
| 8 | **H10** | Tek Ajan Switch-II Küçük Molekül Monoterapisi (Referans Kontrol Kolu) | **64.2** | `[58.0-70.5]` | `22` / `20` | `PMID 34889605; PMID 38975874` |
| 9 | **H9** | Oral Makrosiklik Peptit (LUNA18 Sınıfı) — Asp12 Seçicilik Mühendisliği (Yüksek Risk) | **63.0** | `[57.6-68.0]` | `0` / `10` | `PMID 37463267 (Tanada 2023 JACS)` |
| 10 | **H5** | G12D PDB 8QVU / 7RPZ Çıkış Vektörlü (C29/C30) Yeni Nesil VHL PROTAC Optimizasyonu | **62.4** | `[58.2-66.6]` | `6` / `2` | `PMID 39298590 (Popow 2024; PDB 8QVU/8QU8); PMID 34889605 (PDB 7RPZ)` |

*\*Rubrik skoru varsayımlara dayalı, deneysel olarak doğrulanmamış bir önceliklendirme sırasıdır; gerçek klinik başarı olasılığı değildir.*

---

## ▶️ Tekrarlanabilir Çalıştırma

```bash
pip install -r requirements.txt
python run_all.py
```
