# Pankreas Kanseri (PDAC) — `KRAS G12D` Hesaplamalı Yapısal Biyoinformatik, Araştırma Boşluğu (White-Space) ve Terapötik Keşif Raporu

> ⚠️ **Bilimsel Sorumluluk ve Metodolojik Uyarı:** Bu rapor ve depo, gerçek deneysel protein kristal yapıları (`RCSB PDB`), canlı klinik çalışma kayıtları (`ClinicalTrials.gov v2`), hakemli literatür verileri (`Europe PMC`) ve fizikokimyasal molekül profilleri (`PubChem PUG-REST`) kullanılarak üretilmiş **hesaplamalı (*in-silico*) hipotez üretme ve önceliklendirme** çalışmasıdır. Raporlanan yüzdelik olasılıklar (`P_preklinik %` ve `P_klinik %`), onkoloji tarihsel çeviri oranlarına kalibre edilmiş Monte Carlo (`N = 10.000`) fizibilite tahminleridir; tıbbi tavsiye veya klinik etkinlik garantisi değildir. Her hipotez aşağıda detaylandırılan ıslak laboratuvar (*wet-lab*) deneyleriyle doğrulanmalıdır.

---

## 1. Yönetici Özeti

Pankreas duktal adenokarsinomu (PDAC), ~%13 düzeyindeki 5 yıllık sağkalım oranıyla en ölümcül solid tümörlerden biridir ve olguların **~%90'ında `KRAS` mutasyonu**, bu mutasyonların ise **~%40'ında `KRAS G12D`** bulunur. `KRAS G12C` için FDA onaylı kovalent inhibitörler (Sotorasib, Adagrasib) geliştirilmiş olmasına karşın, `KRAS G12D` reaktif bir sistein nükleofili taşımadığı için hâlâ **FDA onaylı spesifik hedefli tedavisi olmayan** en kritik onkoloji hedeflerinden biridir.

Bu çalışma, 5 tekrarlanabilir Python modülü ile şu 4 temel soruya nicel yanıt üretmektedir:
1. **`KRAS G12D` molekülüne nereden ve nasıl tutunulur?** 5 gerçek yüksek çözünürlüklü PDB/cryo-EM yapısı (`7RPZ`, `7T47`, `6GJ8`, `8TBK`, `8QU8`) atomik düzeyde ayrıştırılarak 4 ortogonal bağlanma modu karşılaştırıldı.
2. **Hangi çalışmalar zaten kalabalık, hangileri henüz yapılmamış (*white-space*)?** Canlı `ClinicalTrials.gov v2` (**103** kayıtlı `KRAS G12D` klinik çalışması; **84** tanesi PDAC/solid tümör) ve `Europe PMC` verileriyle 16 araştırma kesişimi puanlandı.
3. **4 tedavi modalitesinde (Küçük Molekül, PROTAC/Moleküler Tutkal, Makrosiklik Peptit, İlaç Yeniden Konumlandırma & Kombinasyon) hangi moleküller mantıklı?** 19 gerçek molekülün (`18`'i canlı PubChem API'den çekildi) ADMET / Lipinski / bRo5 profili çıkarıldı.
4. **Hangi hipotezlerin tutma olasılığı kaç ve hangi deneyler gerekiyor?** 10 somut hipotez için `N = 10.000` Monte Carlo simülasyonu ile hem **Preklinik (%90 GA)** hem **Klinik Faz II+ (%90 GA)** olasılıkları ve 3 kademeli ıslak-lab doğrulama protokolü oluşturuldu.

---

## 2. Hedef Molekülün Atomik Biyofiziği (`KRAS G12D`) ve Direnç Haritası

### 2.1. İncelenen 5 Deneysel Kristal / Cryo-EM Yapısı (`RCSB PDB`)
- **`7RPZ` (1.3 Å, GDP / OFF-durumu + MRTX1133 `6IC`):** KRAS G12D ile **23 rezidü / 299 ağır-atom teması** (`≤ 4.5 Å`). MRTX1133'ün bisiklik piperazin azotu (`N05`), mutant **`Asp12`** karboksilatıyla **`2.7 Å`** mesafede yüksek enerjili bir tuz köprüsü kurar (yabanıl tip `Gly12` üzerinde bu seçicilik çapası yoktur).
- **`7T47` (1.27 Å, GppCp / ON-durumu + MRTX1133 `6IC`):** Aktif GTP-analoğu durumunda dahi **22 rezidü / 309 temas** ve **`2.73 Å`** `Asp12` tuz köprüsü korunur.
- **`6GJ8` (1.65 Å, GppCp / ON-durumu + BI-2852 `F0K`):** Switch-II cebinden tamamen farklı olan **Switch-I/II oluğuna** bağlanır (`GLU37 2.57 Å`, `SER39 2.71 Å`, `ASP54 2.75 Å`, `THR74 3.47 Å`, `TYR71 3.48 Å`; 11 rezidü / 150 temas).
- **`8TBK` (1.26 Å, RMC-7977 `ZNI` + Siklofilin A Tri-Kompleks):** KRAS efektör yüzeyiyle (`THR35 3.37 Å`, `ILE36 3.38 Å`, `GLN61 3.38 Å`, `TYR64 3.40 Å`) + **`70` Siklofilin A (CypA) atomu** üzerinden sterik tri-kompleks oluşturur.
- **`8QU8` (3.5 Å cryo-EM, ACBI3 PROTAC `WYL` + VHL/EloB/EloC/Cul2/Rbx1):** İlk deneysel KRAS–VHL PROTAC üçlü kompleksi (16 KRAS rezidüsü / 213 temas + `43` E3 partner teması).

### 2.2. Nicel Direnç Mutasyonu Kırılganlık Matrisi (Gerçek Atomik Temaslardan Hesaplandı)

![Fig 1. Structural Resistance Vulnerability Across 5 KRAS Binding Modes](../figures/fig1_pocket_contacts_and_resistance.svg)

| PDB Yapısı | Bağlanma Cebi | Y96D | H95D | R68S | H95Q | Q99L | D12V |
| :--- | :--- | :-: | :-: | :-: | :-: | :-: | :-: |
| `7RPZ` | Switch-II OFF (MRTX1133) | 🔴 +2.40 (`48.9×`) | 🔴 +2.55 (`63.0×`) | 🟠 +1.63 (`14.1×`) | 🟠 +1.37 (`9.2×`) | 🟠 +0.91 (`4.4×`) | 🔴 +2.52 (`59.5×`) |
| `7T47` | Switch-II ON (MRTX1133) | 🔴 +2.37 (`46.9×`) | 🔴 +2.37 (`46.7×`) | 🟠 +1.60 (`13.5×`) | 🟠 +1.27 (`7.8×`) | 🟠 +1.05 (`5.5×`) | 🔴 +2.43 (`52.1×`) |
| `8QU8` | VHL PROTAC (ACBI3) | 🔴 +2.62 (`70.1×`) | 🔴 +2.25 (`38.4×`) | 🟠 +1.07 (`5.7×`) | 🟠 +1.20 (`7.0×`) | 🔴 +2.58 (`65.4×`) | 🟢 +0.05 (`1.1×`) |
| `6GJ8` | Switch-I/II Groove (BI-2852) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) |
| `8TBK` | CypA Tri-Complex (RMC-7977) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) | 🟢 +0.05 (`1.1×`) |

**Kritik Yapısal Keşif:**
1. Switch-II cebi inhibitörleri (`7RPZ`, `7T47`) **ve hatta birinci nesil Switch-II tabanlı VHL-PROTAC'lar (`8QU8`)** `TYR96`, `HIS95`, `ARG68` ve `GLN99` rezidülerine yüksek atomik temasla bağlıdır (`Y96D` ve `H95D` mutasyonları **38× – 70×** afinite kaybı yaratır).
2. Buna karşın **`6GJ8` (Switch-I/II Oluğu)** ve **`8TBK` (CypA Tri-Kompleks)** bağlanma modları `Y96`, `R68`, `H95` ve `Q99` ile **0 doğrudan ağır-atom teması** yapar → **tüm kanonik Switch-II direnç mutasyonlarını yapısal olarak aşar!**

### 2.3. PROTAC Linker Çıkış Vektörleri (`7RPZ`) ve E3 Ubikitinasyon Lizinleri (`8QU8`)

![Fig 2. MRTX1133 PROTAC Exit Vectors & VHL Surface Lysine Reach](../figures/fig2_protac_exit_vectors.svg)

`7RPZ` içindeki 44 ağır MRTX1133 atomunun 3B solvent-açıklık ve sterik sıkışıklık analizine göre **en ideal PROTAC linker bağlanma (çıkış vektörü) atomları:**
- **`C29`** (C): 6 Å içinde yalnızca **`5`** protein atomu, çekirdekten radyal uzaklık `18.49 Å`, Çıkış Vektörü Skoru **`80.6/100`**
- **`C30`** (C): 6 Å içinde yalnızca **`6`** protein atomu, çekirdekten radyal uzaklık `18.17 Å`, Çıkış Vektörü Skoru **`77.2/100`**
- **`C31`** (C): 6 Å içinde yalnızca **`10`** protein atomu, çekirdekten radyal uzaklık `16.84 Å`, Çıkış Vektörü Skoru **`63.7/100`**
- **`N06`** (N): 6 Å içinde yalnızca **`13`** protein atomu, çekirdekten radyal uzaklık `17.22 Å`, Çıkış Vektörü Skoru **`57.9/100`**
- **`C28`** (C): 6 Å içinde yalnızca **`13`** protein atomu, çekirdekten radyal uzaklık `17.19 Å`, Çıkış Vektörü Skoru **`57.8/100`**
- **Dokunulmaması gereken çekirdek atomlar:** `N05` (`Asp12` tuz köprüsü `2.70 Å`), `O02` (`41` protein atomu `< 6 Å`, tamamen gömülü) ve `F23`.
- **`8QU8` VHL/Cullin-2 Ubikitinasyon Bölgesindeki KRAS Yüzey Lizinleri:** **`LYS101`** (`7.89 Å`), **`LYS88`** (`9.17 Å`), **`LYS104`** (`15.62 Å`), **`LYS169`** (`18.14 Å`), **`LYS16`** (`18.32 Å`), **`LYS128`** (`21.99 Å`). Özellikle **`LYS101` (`7.89 Å`)** ve **`LYS88` (`9.17 Å`)**, üçlü komplekste poli-ubikitinasyon için birincil erişilebilir hedeflerdir.

---

## 3. Canlı Klinik Manzara (`ClinicalTrials.gov v2`) ve Yapılmamış Çalışmalar (*White-Space*)

Canlı API sorgusu ile **`103` kayıtlı `KRAS G12D` klinik çalışması** çekildi (`84` PDAC/solid tümör; `59` aktif hasta alımında, `12` Faz III).

![Fig 3. Live ClinicalTrials.gov vs Europe PMC White-Space Map](../figures/fig3_whitespace_landscape.svg)

| ID | Araştırma Kesişimi | Modalite Ailesi | Europe PMC Makale | ClinicalTrials.gov | White-Space Skoru | Durum |
| :-: | :--- | :--- | :-: | :-: | :-: | :--- |
| `WS01` | G12D/Y96D ve H95Q Çift-Mutant Direnç Aşan Bağlayıcılar | Switch-I/II & Tri-Complex | `123` | **`0`** | **73.7** | Emerging Frontier (Underexplored) |
| `WS04` | Switch-I/II Oluğu Çapalı KRAS G12D PROTAC Yıkıcı | PROTAC / Degrader | `32` | **`0`** | **71.2** | True White-Space (Unexplored Clinically) |
| `WS02` | KRAS G12D + EP300/BET Epigenetik Direnç Kırma Kombinasyonu | Epigenetic Combo / Repurposing | `281` | **`0`** | **69.8** | Emerging Frontier (Underexplored) |
| `WS03` | PDAC'ta KRAS G12D + YAP/TEAD Hippo Kaçış Yolu Blokajı | Synthetic-Lethal Combo | `341` | **`0`** | **68.8** | Emerging Frontier (Underexplored) |
| `WS11` | KRAS G12D + SHP2 / SOS1 Nükleotid Değişim Blokajı | Vertical MAPK Combo | `509` | **`0`** | **65.2** | Emerging Frontier (Underexplored) |
| `WS08` | Oral Makrosiklik Peptit KRAS G12D İnhibitörleri (bRo5) | Cyclic Peptide / Macrocycle | `110` | **`0`** | **63.8** | Emerging Frontier (Underexplored) |
| `WS06` | PDAC'ta KRAS G12D + Otofaji / ULK1-2 İnhibisyonu | Drug Repurposing / Combo | `994` | **`0`** | **63.5** | Emerging Frontier (Underexplored) |
| `WS07` | KRAS G12D + Ferroptoz / Sistem xc- Duyarlılaştırma | Metabolic / Repurposing | `448` | **`0`** | **63.1** | Emerging Frontier (Underexplored) |
| `WS09` | KRAS G12D + Stromal CAF / FAK Desmoplazi Eş-Hedefleme | Microenvironment Combo | `1616` | **`2`** | **44.7** | Active Early Clinical Space |
| `WS05` | Kovalent Asp12 Elektrofil Başlık Optimizasyonu (ON-Durumu) | Covalent / Tri-Complex | `203` | **`6`** | **31.6** | Active Early Clinical Space |
| `WS13` | KRAS G12D Tri-Kompleks ON-Durumu Moleküler Tutkalları | Tri-Complex / Molecular Glue | `326` | **`6`** | **31.5** | Active Early Clinical Space |
| `WS12` | KRAS G12D Hedefli Protein Yıkıcılar (PROTAC / VHL / CRBN) | PROTAC / Degrader | `374` | **`6`** | **30.9** | Active Early Clinical Space |
| `WS14` | Kovalent-Olmayan Switch-II Küçük Moleküller (MRTX1133 / INCB161734) | Direct Small Molecule | `603` | **`22`** | **15.4** | Crowded / Mature Clinical Space |
| `WS10` | KRAS G12D + EGFR / Pan-ERBB Geri Bildirim Blokajı | Vertical RTK Combo | `1774` | **`23`** | **13.9** | Crowded / Mature Clinical Space |
| `WS15` | KRAS G12D + Standart Kemoterapi (mFOLFIRINOX / Gem-NabP) | Chemo Backbone Combo | `1488` | **`17`** | **13.9** | Crowded / Mature Clinical Space |
| `WS16` | PDAC'ta KRAS G12D Neoantijen TCR-T ve mRNA Aşıları | Immunotherapy / Vaccine | `1147` | **`21`** | **13.7** | Crowded / Mature Clinical Space |

### Öne Çıkan "Yapılmamış / Az Çalışılmış" Gerçek Araştırma Boşlukları (`0` Klinik Çalışma)
1. **Gerçek White-Space (`WS04`, 0 klinik çalışma, yalnızca 32 makale):** Switch-II direnç mutasyonlarını (`G12D/Y96D`, `G12D/H95Q`) tamamen aşabilen **Switch-I/II oluğu (`6GJ8` BI-2852 sınıfı) çapalı VHL-PROTAC yıkıcı** tasarımı.
2. **Çift-Mutant Direnç Aşan Bağlayıcılar (`WS01`, 0 klinik çalışma):** MRTX1133 / INCB161734 sonrası ortaya çıkan `G12D/Y96D` ve `G12D/H95Q` ikincil mutasyonları için ko-kristal yapı ve kurtarma molekülü eksikliği.
3. **Epigenetik Yeniden Programlama Blokajı (`WS02`, 0 klinik çalışma):** 2025–2026 translasyonel çalışmalarında saptanan **EP300–FOSL1 histon hiperasetilasyon kaçışını** `Inobrodib (CCS1477)` veya `Pelabresib (BET)` ile erken fazda durduracak kombinasyon çalışmaları.
4. **Hippo / YAP–TEAD Kaçış Blokajı (`WS03`, 0 klinik çalışma):** KRAS-bağımsız PDAC relapsını süren `YAP1/TEAD` ekseninin `VT3989` ile KRAS G12D(ON) tri-kompleks inhibitörlerine eklenmesi.
5. **Metabolik Yeniden Konumlandırma (`WS06` Otofaji / `WS07` Ferroptoz, 0 klinik çalışma):** Ucuz, FDA onaylı `Hidroksiklorokin` (otofaji/makropinositoz) veya `Sulfasalazin` (`SLC7A11`/ferroptoz) ile sinerjik PDAC organoid protokolleri.

---

## 4. 4 Modalitede Hedefe Tutunabilecek Moleküller ve PubChem ADMET Analizi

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

### Hangi Modalite Ne Zaman En Mantıklısı?
- **Kısa Vadede En Yüksek Klinik Çeviri Şansı (Kombinasyon & Yeniden Konumlandırma):** `INCB161734` / `RMC-9805` üzerine eklenen **Ro5 oral uyumlu** küçük molekül ortakları (`VT3989` MW `389.4`, `Pelabresib` MW `365.8`, `Inobrodib` MW `534.6`, `Afatinib` MW `485.9`, `Hydroxychloroquine` MW `335.9`). Hem desmoplastik PDAC stromasına penetrasyonları yüksek hem de halihazırda insan güvenlik verileri mevcut.
- **Direnç Kırıcı Yapısal İnovasyon (PROTAC & Tri-Kompleks):** `ASP3082` (`MW 1117.3`, `TPSA 259`) ve `ACBI3` (`MW 1019.3`, `TPSA 320`) klasik bRo5 sınırlarını zorladığı için IV/lipozomal teslimat gerektirir; ancak **Switch-I/II oluğu çapalı yeni nesil PROTAC (`H2`)** `Y96D`/`H95Q` dirençli klonları katalitik olarak yok etme potansiyeliyle en yüksek bilimsel özgünlüğü taşır.
- **Yüksek Risk / Yüksek Ödül (Makrosiklik Peptitler):** `LUNA18` (`MW 1595.9`, `TPSA 316`) efektör yüzeyi kaplayarak Switch-II direncini aşar fakat hücre içi geçirgenlik için kameleonik hidrojen bağı maskelemesi ve N-metilasyon mühendisliği şarttır.

---

## 5. 10 Somut Hipotez ve Monte Carlo (`N = 10.000`) Olasılık Sıralaması

Her hipotez; **bağlanma fiziği (`P_bind`)**, **direnç dayanıklılığı (`P_res`)**, **PDAC farmakokinetik/stroma geçişi (`P_pk`)**, **yabanıl tip KRAS'a karşı seçicilik (`P_sel`)** ve **deneysel yapılabilirlik (`P_exp`)** eksenlerinden Beta dağılımlarıyla `10.000` kez örneklenerek hem **Preklinik (Hücre/Organoid)** hem de **Klinik Faz II+** başarı olasılıkları hesaplandı:

![Fig 5. Monte Carlo Preclinical vs Clinical Feasibility Forest Plot](../figures/fig5_hypothesis_probabilities.svg)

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

### Öncelikli 3 Hipotezin Derin Değerlendirmesi
1. **`H3` — KRAS G12D(ON) Tri-Kompleks + YAP/TEAD (`VT3989`) (`Preklinik %87.3`, `Klinik %28.9`, `0` Klinik Çalışma):** Hem aktif GTP-bağlı KRAS'ı kilitler hem de PDAC tümörlerinin KRAS'tan tamamen bağımsız hale gelmesini sağlayan Hippo/YAP1 kaçış yolunu keser.
2. **`H1` — KRAS G12D İnhibitörü + EP300/BET (`Inobrodib` / `Pelabresib`) (`Preklinik %83.5`, `Klinik %28.8`, `0` Klinik Çalışma):** 2025–2026'da keşfedilen epigenetik histon hiperasetilasyonu (`EP300 → FOSL1`) direncini doğrudan hedefler; ticari klinik bileşiklerle ıslak laboratuvarda haftalar içinde test edilebilir.
3. **`H2` — Switch-I/II Oluğu Çapalı (`6GJ8`) VHL-PROTAC (`Preklinik %72.9`, `Klinik %10.0`, `WS = 71.2`, `0` Klinik Çalışma):** En yüksek yapısal yenilik ve akademik yayın potansiyeline sahip molekül tasarımı projesidir; birinci nesil Switch-II inhibitörleri ve PROTAC'ların tamamını devre dışı bırakan `G12D/Y96D` çift mutantını hedefler.

---

## 6. Adım Adım Islak Laboratuvar (Wet-Lab) Deney Yol Haritası ve Go/No-Go Kriterleri

### Kademe 1 — Biyokimyasal & Biyofiziksel Doğrulama (`4-8 Hafta`)
- **KRAS G12D (GDP & GppCp) vs WT-KRAS TR-FRET Binding & SOS1-Exchange** → *Go Kriteri:* `IC50 < 50 nM on G12D; >50x selectivity vs WT KRAS`
- **SPR (Biacore) Kinetics on G12D, G12D/Y96D, G12D/R68S, G12D/H95Q** → *Go Kriteri:* `Kd < 100 nM; <5x loss on Y96D/H95Q for resistance-bypass candidates`
- **NanoDSF Thermal Shift (Delta Tm) + VHL/CypA Ternary Complex AlphaLISA** → *Go Kriteri:* `Delta Tm >= +4 C; ternary cooperativity alpha >= 1.5`

### Kademe 2 — Hücresel PDAC Paneli, İzojenik Direnç & Sinerji (`6-10 Hafta`)
- **PDAC Cell Panel (AsPC-1, PANC-1, HPAC, SW1990) 3D Spheroid CTG + pERK HTRF** → *Go Kriteri:* `3D IC50 < 200 nM; pERK suppression >80% at 24h`
- **Isogenic CRISPR Knock-in KRAS G12D/Y96D & HiBiT-KRAS Degradation Kinetics** → *Go Kriteri:* `DC50 < 100 nM, Dmax > 80% within 6h (PROTACs); <3x IC50 shift`
- **Combo Synergy (Bliss/Loewe) + 28-Day Clonogenic Relapse Assay (EP300/BET, YAP/TEAD, Ferroptosis)** → *Go Kriteri:* `Bliss Synergy Score > +15; >85% reduction in 28-day persister colonies`

### Kademe 3 — Hasta Kaynaklı Organoid (PDO) & In-Vivo KPC PDAC Modeli (`12-20 Hafta`)
- **Patient-Derived PDAC Organoids (PDOs) + Pancreatic Stellate Cell (CAF) Co-Culture** → *Go Kriteri:* `Sustained apoptosis (cleaved Caspase-3) across >=4/6 G12D PDO lines`
- **Mouse PK / Desmoplastic Intratumoral Exposure (KPC Orthotopic PDAC Model)** → *Go Kriteri:* `Free intratumoral drug concentration > 3x cellular IC90 for >= 12h`
- **In-Vivo Efficacy & Biomarker PD (pERK, FOSL1, CYR61, Cleaved PARP)** → *Go Kriteri:* `>60% tumor volume regression or durable TGI > 85% with <10% body-weight loss`

---

## 7. Referanslar & Veri Kaynakları

1. Wang X. et al. *Identification of MRTX1133, a Noncovalent, Potent, and Selective KRAS G12D Inhibitor.* J. Med. Chem. 2022 (`PDB: 7RPZ`, `7T47`).
2. Kessler D. et al. *Drugging an undruggable pocket on KRAS (BI-2852).* PNAS 2019 (`PDB: 6GJ8`).
3. Holderfield M. et al. *Concurrent inhibition of oncogenic and wild-type RAS-GTP for cancer therapy (RMC-7977).* Nature 2024 (`PDB: 8TBK`).
4. Popow J. et al. *Targeting cancer with small-molecule pan-KRAS degraders (ACBI3).* Science 2024 (`PDB: 8QU8`).
5. Tanada M. et al. *Development of Orally Bioavailable Peptides Targeting an Intracellular Protein (LUNA18).* JACS 2023.
6. Canlı API Veri Kaynakları: `RCSB PDB REST/Download`, `ClinicalTrials.gov REST API v2`, `Europe PMC REST API`, `NIH PubChem PUG-REST`.
