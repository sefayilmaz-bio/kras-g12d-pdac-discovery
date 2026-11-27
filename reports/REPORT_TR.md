# Pankreas Kanseri (`PDAC`) — `KRAS G12D` Hesaplamalı Yapı Analizi ve Hipotez Önceliklendirme Taslağı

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

| PDB | Doğrulanan Alel | Bağlanma Modu | Y96 | H95 | R68 | Q99 | Pos 12 | Y64 |
| :--- | :-: | :--- | :-: | :-: | :-: | :-: | :-: | :-: |
| [`7RPZ`](https://www.rcsb.org/structure/7RPZ) | **G12D** | Switch-II Pocket (OFF-state) | **`29`** (3.29 Å) | **`28`** (2.83 Å) | **`23`** (3.01 Å) | **`15`** (3.46 Å) | **`15`** (2.70 Å) | **`33`** (3.26 Å) |
| [`7T47`](https://www.rcsb.org/structure/7T47) | **G12D** | Switch-II Pocket (ON-state) | **`29`** (3.27 Å) | **`27`** (2.88 Å) | **`22`** (2.95 Å) | **`20`** (3.48 Å) | **`15`** (2.73 Å) | **`35`** (3.09 Å) |
| [`8QVU`](https://www.rcsb.org/structure/8QVU) | **G12D** | Switch-II PROTAC Ternary (G12D Crystal) | **`32`** (3.40 Å) | **`24`** (3.34 Å) | **`10`** (3.31 Å) | **`14`** (3.31 Å) | `0` (>4.5 Å) | **`33`** (3.25 Å) |
| [`8QU8`](https://www.rcsb.org/structure/8QU8) | **G12V** | Switch-II PROTAC (G12V Cryo-EM Ref) | **`26`** (3.41 Å) | **`17`** (2.86 Å) | **`13`** (3.43 Å) | **`27`** (2.79 Å) | `0` (>4.5 Å) | **`15`** (3.63 Å) |
| [`6GJ8`](https://www.rcsb.org/structure/6GJ8) | **G12D** | Switch-I/II Groove | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) |
| [`8TBK`](https://www.rcsb.org/structure/8TBK) | **G12C** | Tri-Complex Interface (G12C Proxy) | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) | `0` (>4.5 Å) | **`40`** (3.40 Å) |

### Yapısal Temas Gözlemleri (Hipotezler ve Kısıtlar)
1. **Gerçek `G12D` PROTAC Kristali (`8QVU`) Switch-II Temaslarını Korur:** `ACBI3` (`8QVU`), `MRTX1133` (`7RPZ`/`7T47`) gibi Switch-II duvarındaki **`TYR96` (`32` temas, `3.40 Å`)**, **`HIS95` (`24` temas, `3.34 Å`)** ve **`TYR64` (`33` temas, `3.25 Å`)** rezidüleriyle yoğun doğrudan temas kurar. Bu nedenle `Y96D`/`H95Q` gibi Switch-II mutasyonlarının (*Dilly et al., Cancer Discov 2024, PMID `38975874`*) Switch-II tabanlı PROTAC'ları da etkileme riski deneysel olarak (SPR/HiBiT) test edilmelidir.
2. **`0` Doğrudan Temas = "Dirençten Muaf" Demek Değildir:** `6GJ8` ve `8TBK` yapılarında `Y96`, `H95`, `R68` ve `Q99` ile `≤ 4.5 Å` doğrudan temas ölçülmemiştir; ancak **`8TBK` toplam KRAS temaslarının %33.9'unu tek başına `TYR64` (`40` temas, `3.40 Å`) üzerinden** ve ayrıca Siklofilin A (`CypA` / `PPIA`) arayüzünden kurar. Allosterik konformasyon değişimleri veya kendi ceplerine özgü direnç mutasyonları saf geometrik temas sayımıyla dışlanamaz.

---

## 3. PROTAC Geometrik Analizi: `7RPZ` Solvent Açıklığı & `8QVU` (`G12D`) VHL Lizinleri

![Fig 2. MRTX1133 Solvent Exposure & True G12D VHL Lysines](../figures/fig2_protac_exit_vectors.svg)

- **`7RPZ` (`G12D`) üzerinde MRTX1133'ün en düşük sterik sıkışıklığa sahip (solvent-açık) atomları:**
- **`C29`** (C): 6 Å içinde `5` protein atomu, çekirdekten uzaklık `18.49 Å`, Geometrik Açıklık İndeksi `80.6/100`
- **`C30`** (C): 6 Å içinde `6` protein atomu, çekirdekten uzaklık `18.17 Å`, Geometrik Açıklık İndeksi `77.2/100`
- **`C31`** (C): 6 Å içinde `10` protein atomu, çekirdekten uzaklık `16.84 Å`, Geometrik Açıklık İndeksi `63.7/100`
- **`N06`** (N): 6 Å içinde `13` protein atomu, çekirdekten uzaklık `17.22 Å`, Geometrik Açıklık İndeksi `57.9/100`
  *(Buna karşılık `N05` [Asp12 `2.70 Å`] ve gömülü `O02` [`41` protein atomu `< 6 Å`] çekirdek temasları için kritiktir.)*
- **Gerçek `G12D` VHL Kristalinde (`8QVU`) E3 Arayüzüne En Yakın KRAS Yüzey Lizinleri:** **`LYS101`** (`8.00 Å`), **`LYS165`** (`9.80 Å`), **`LYS128`** (`10.22 Å`), **`LYS104`** (`12.74 Å`), **`LYS16`** (`16.46 Å`).  
  *(Karşılaştırma — `8QU8` [`G12V` tam Cullin-2 cryo-EM]: **`LYS101`** (`7.89 Å`), **`LYS88`** (`9.17 Å`), **`LYS104`** (`15.62 Å`), **`LYS169`** (`18.14 Å`). Her iki yapıda da **`LYS101` (~8 Å)** VHL arayüzüne en yakın yüzey lizinidir.)*

---

## 4. Çift-Kapsamlı Klinik Çalışma (`ClinicalTrials.gov v2`) ve PubMed Sorgu Denetimi

Dar `"KRAS G12D"` sorgusu **`103` çalışma** döndürdü (`84` PDAC/solid tümör). Anahtar kelime körlüğünü önlemek için her başlık ayrıca geniş `"KRAS + pancreatic"` sorgusuyla da ölçüldü:

![Fig 3. Dual-Scope ClinicalTrials.gov Query Audit](../figures/fig3_whitespace_landscape.svg)

| ID | Araştırma Kesişimi | PubMed | Dar `KRAS G12D` Çalışma | Geniş `KRAS+PDAC` Çalışma | Örnek NCT | Sorgu Seyreklik İndeksi |
| :-: | :--- | :-: | :-: | :-: | :--- | :-: |
| `WS01` | G12D/Y96D ve H95Q Çift-Mutant Direnç Araştırmaları | `0` | `0` | **`0`** | `—` | `100.0` |
| `WS04` | Switch-I/II Oluğu Çapalı PROTAC Kavramı (BI-2852 Sınıfı) | `0` | `0` | **`0`** | `—` | `100.0` |
| `WS03` | PDAC'ta KRAS G12D + YAP/TEAD Hippo Kaçış Yolu Blokajı | `13` | `0` | **`0`** | `—` | `90.8` |
| `WS02` | KRAS G12D + BET / Asetilasyon Epigenetik Direnç Kombinasyonu | `9` | `0` | **`1`** | `NCT02259114` | `90.4` |
| `WS07` | KRAS G12D + Ferroptoz / Sistem xc- Duyarlılaştırma | `14` | `0` | **`1`** | `NCT06048367` | `89.4` |
| `WS08` | Oral Makrosiklik Peptit RAS İnhibitörleri (LUNA18 Sınıfı) | `2` | `0` | **`10`** | `NCT06821542; NCT02707393; NCT02254967` | `85.2` |
| `WS06` | KRAS G12D + Otofaji / ULK1-2 (Not: Önceki HCQ PDAC Çalışmaları Karışık/Negatif) | `33` | `0` | **`5`** | `NCT05630989; NCT04132505; NCT06229340` | `83.6` |
| `WS11` | KRAS G12D + SHP2 / SOS1 Nükleotid Değişim Blokajı | `11` | `0` | **`9`** | `NCT05288205; NCT04330664; NCT04975256` | `82.0` |
| `WS09` | KRAS G12D + Stromal CAF / FAK Desmoplazi Eş-Hedefleme | `22` | `2` | **`4`** | `NCT03608631; NCT07020221` | `67.6` |
| `WS12` | KRAS G12D Hedefli Protein Yıkıcılar (ASP3082 / ACBI3 Sınıfı) | `38` | `6` | **`2`** | `NCT07483983; NCT05382559; NCT07395024` | `51.5` |
| `WS05` | Kovalent Asp12 Elektrofilik Tri-Kompleks (ON-Durumu) | `4` | `6` | **`8`** | `NCT06162221; NCT06040541; NCT07777822` | `50.2` |
| `WS13` | KRAS G12D Tri-Kompleks ON-Durumu Moleküler Tutkalları | `14` | `6` | **`11`** | `NCT06162221; NCT06040541; NCT07777822` | `45.0` |
| `WS15` | KRAS G12D + Standart Kemoterapi (mFOLFIRINOX / Gem-NabP) | `96` | `17` | **`17`** | `NCT07438106; NCT06179160; NCT07640295` | `28.2` |
| `WS16` | PDAC'ta KRAS G12D Neoantijen TCR-T ve mRNA Aşıları | `32` | `21` | **`21`** | `NCT06690281; NCT06484556; NCT05631899` | `27.3` |
| `WS14` | Kovalent-Olmayan Switch-II Küçük Moleküller (MRTX1133 / INCB161734) | `142` | `22` | **`20`** | `NCT07438106; NCT06385678; NCT07913360` | `25.6` |
| `WS10` | KRAS G12D + EGFR / Pan-ERBB Geri Bildirim Blokajı | `14` | `23` | **`60`** | `NCT07644559; NCT06385678; NCT07913360` | `18.5` |

**Sorgu Yorumunda Önemli Düzeltmeler:**
- **Hidroksiklorokin (HCQ) / Otofaji Uyarısı (`WS06`):** Dar `"KRAS G12D"` sorgusunda `0` görünse de, pankreas kanserinde otofaji inhibisyonu için hidroksiklorokin randomize Faz II klinik çalışmalarda denenmiş ve metastatik PDAC'ta gemsitabin/nab-paklitaksel'e eklenmesinin **genel sağkalımı (OS) iyileştirmediği** gösterilmiştir (*Karasic et al., JAMA Oncol 2019, PMID `31120501`*; preoperatif çalışma: *Zeh et al., Clin Cancer Res 2020, PMID `32156749`*). Öte yandan `KRAS G12D` inhibisyonuna karşı `AGER`-bağımlı makropinositoz direnci bildirilmiştir (*Li et al., Sci Transl Med 2025, PMID `39879317`*); bu nedenle düz HCQ yerine seçici `ULK1/2` veya makropinositoz hedefleri incelenmelidir.
- **BET / Asetilasyon Direnci (`WS02`):** `MRTX1133` direncinin PDAC modellerinde **BET inhibisyonuna artan duyarlılıkla** ilişkili olduğu (*Principe et al., Mol Cancer Ther 2026, PMID `41527355`*) ve `HDAC5` kaybının `c-Myc` asetilasyonu üzerinden KRAS inhibisyon direncini tetiklediği (*Chen et al., J Clin Invest 2026, PMID `41379561`*) hakemli literatürde bildirilmiştir.

---

## 5. 4 Modalitede 19 Molekülün Canlı PubChem ADMET Profili ve Kısıtları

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

## 6. Varsayımlara Dayalı Hipotez Önceliklendirme Rubriği (Gerçek Klinik Olasılık Değildir!)

Aşağıdaki skorlar (`0–100`), 5 açık rubrik kriterinin (`mekanistik kanıt`, `Switch-II ortogonalliği`, `PubChem PK/teslimat`, `ıslak-lab erişilebilirliği`, `sorgu seyrekliği`) ağırlıklı ortalaması ve `N = 10.000` Dirichlet ağırlık duyarlılığı aralığıdır. **Bunlar deneysel olarak doğrulanmamış, varsayımlara dayalı sıralama puanlarıdır — klinik başarı yüzdesi olarak okunmamalıdır.**

![Fig 5. Heuristic Hypothesis Prioritization Rubric & Weight Sensitivity](../figures/fig5_hypothesis_probabilities.svg)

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

### Öne Çıkan Kısıtlar ve Riskler (Her Hipotez İçin Açık Notlar)
- **`H1` (BET Kombinasyonu, `PMID 41527355`):** BET inhibitörlerinin trombositopeni/hematolojik toksisitesi nedeniyle aralıklı dozlama şemaları test edilmelidir.
- **`H2` (Tri-Kompleks + YAP/TEAD, `PMID 38589574`, `38975874`):** Tri-kompleks direnci Switch-I (`Y64`) veya `PPIA` (`CypA`) mutasyonlarıyla yine gelişebilir; TEAD inhibitörlerinde böbrek/proteinüri güvenliği izlenmelidir.
- **`H4` (Otofaji/Makropinositoz):** Metastatik PDAC'ta negatif sonuç veren HCQ+kemoterapi RCT'si (*PMID `31120501`*) nedeniyle düz HCQ yerine seçici `ULK1/2` veya makropinositoz inhibitörleri (`PMID 39879317`) önceliklendirilmiştir.
- **`H7` (Ferroptoz / Sulfasalazin, `PMID 32241947`):** Oral sulfasalazinin kalın bağırsakta hızlı azo-parçalanması nedeniyle PDAC tümör içi sistemik konsantrasyonu düşüktür; yalnızca *in-vitro* araç olarak görülmeli, *in-vivo* için sistemik `SLC7A11`/sisteinaz analogları gerekir.
- **`H8` (`BI-2852` Tabanlı Switch-I/II PROTAC — Yüksek Riskli Erken Kavram):** `BI-2852`'nin zayıf mikromolar hücresel etkinliği ve işlevsiz dimer artefaktı (*PMID `31332011`, `32047043`*) nedeniyle PROTAC linker tasarımından **önce** başlığın monomerik bağlanma afinitesi 20×+ iyileştirilmelidir.

---

## 7. 3 Kademeli Islak Laboratuvar (Wet-Lab) Doğrulama Taslağı

### Kademe 1 — Biyokimyasal & Biyofiziksel Doğrulama (`4-8 Hafta`)
- **KRAS G12D (GDP & GppCp) vs WT-KRAS TR-FRET Binding & SOS1-Exchange** → *Go Kriteri:* `IC50 < 50 nM on G12D; >50x selectivity vs WT KRAS`
- **SPR (Biacore) Kinetics on G12D, G12D/Y96D, G12D/R68S, G12D/H95Q, G12D/Y64A** → *Go Kriteri:* `Directly measure experimental fold-change in Kd (including allosteric mutants)`
- **NanoDSF Thermal Shift + VHL/CypA Ternary Complex AlphaLISA + Native MS Monomer/Dimer Check** → *Go Kriteri:* `Ternary cooperativity alpha >= 1.5; confirm absence of BI-2852-like dimer artifacts`

### Kademe 2 — PDAC Hücre Paneli, İzojenik Direnç & Sinerji (`6-10 Hafta`)
- **PDAC Cell Panel (AsPC-1, PANC-1, HPAC, SW1990) 3D Spheroid CTG + pERK HTRF** → *Go Kriteri:* `3D IC50 < 200 nM; pERK suppression >80% at 24h`
- **Isogenic CRISPR Knock-in KRAS G12D/Y96D & HiBiT-KRAS Degradation Kinetics** → *Go Kriteri:* `DC50 < 100 nM, Dmax > 80% within 6h (PROTACs)`
- **Combo Synergy (Bliss/Loewe) + 28-Day Clonogenic Relapse Assay (BET, YAP/TEAD, ULK1/2)** → *Go Kriteri:* `Bliss Synergy > +15; >80% reduction in 28-day persister colonies`

### Kademe 3 — Hasta Kaynaklı Organoid (PDO) & Ortotopik KPC Modeli (`12-20 Hafta`)
- **Patient-Derived PDAC Organoids (PDOs) + Pancreatic Stellate Cell (CAF) Co-Culture** → *Go Kriteri:* `Sustained apoptosis across >=4/6 G12D PDO lines`
- **Mouse PK / Desmoplastic Intratumoral Exposure (KPC Orthotopic PDAC Model)** → *Go Kriteri:* `Free intratumoral drug concentration > 3x cellular IC90 for >= 12h`
- **In-Vivo Efficacy & Biomarker PD (pERK, MYC, CYR61, Cleaved PARP) + Tolerability** → *Go Kriteri:* `Durable TGI > 85% with acceptable hematologic/GI safety margin`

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
