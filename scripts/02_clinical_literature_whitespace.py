"""
02_clinical_literature_whitespace.py
------------------------------------
Mines live ClinicalTrials.gov REST API v2 and Europe PMC REST API across 16
KRAS G12D x PDAC intersections while explicitly preventing keyword-blind-spot
artifacts:

  - Reports BOTH:
      (A) Narrow trial count: explicit "KRAS G12D" studies matching topic keywords
      (B) Broader trial count: live ClinicalTrials.gov v2 query for
          ("KRAS" AND "pancreatic" AND <topic keywords>) — capturing trials
          registered under general "KRAS-mutant PDAC" without naming "G12D"!
  - Explicitly labels the gap metric as a keyword-query heuristic (NOT a
    complete clinical audit).

Outputs (written to data/):
  - clinical_trials_kras_g12d.csv
  - clinical_landscape_summary.json
  - whitespace_matrix.csv
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
DATA_DIR.mkdir(exist_ok=True)


def fetch_all_kras_g12d_trials() -> list[dict]:
    url = "https://clinicaltrials.gov/api/v2/studies"
    studies = []
    page_token = None

    while True:
        params = {"query.term": "KRAS G12D", "pageSize": 100, "countTotal": "true"}
        if page_token:
            params["pageToken"] = page_token
        r = requests.get(url, params=params, timeout=25)
        r.raise_for_status()
        payload = r.json()
        studies.extend(payload.get("studies", []))
        page_token = payload.get("nextPageToken")
        if not page_token or len(studies) >= 300:
            break

    rows = []
    for st in studies:
        ps = st.get("protocolSection", {})
        idm = ps.get("identificationModule", {})
        stm = ps.get("statusModule", {})
        dsm = ps.get("designModule", {})
        cdm = ps.get("conditionsModule", {})
        arm = ps.get("armsInterventionsModule", {})
        spm = ps.get("sponsorCollaboratorsModule", {})

        nct = idm.get("nctId", "")
        title = idm.get("briefTitle", "")
        status = stm.get("overallStatus", "")
        start_date = stm.get("startDateStruct", {}).get("date", "")
        phases = ",".join(dsm.get("phases", [])) or "NA"
        enrollment = dsm.get("enrollmentInfo", {}).get("count", 0) or 0
        conditions = "; ".join(cdm.get("conditions", []))
        interventions = "; ".join(iv.get("name", "") for iv in arm.get("interventions", []))
        sponsor = spm.get("leadSponsor", {}).get("name", "")

        blob = f"{title} {conditions} {interventions}".lower()
        is_pdac = any(k in blob for k in ["pancrea", "pdac", "solid tumor", "solid neoplasm", "advanced solid"])

        if any(k in blob for k in ["asp3082", "setidegrasib", "degrader", "protac", "pt0253", "rnk08954"]):
            modality = "PROTAC / Degrader"
        elif any(k in blob for k in ["rmc-9805", "rmc-6236", "zoldonrasib", "daraxonrasib", "eras-0015", "tricomplex", "tri-complex", "glue"]):
            modality = "Tri-Complex / Molecular Glue"
        elif any(k in blob for k in ["vaccine", "eli-002", "mrna-", "tcr", "t cell", "t-cell", "til", "car-t", "neoantigen"]):
            modality = "Immunotherapy / TCR / Vaccine"
        elif any(k in blob for k in ["mrtx1133", "hrs-4642", "incb161734", "ly3962673", "gfh375", "tsn1611", "qtx3034", "vs-7375", "ly4066434"]):
            modality = "Direct Small Molecule (G12D / Pan-KRAS)"
        elif any(k in blob for k in ["luna18", "peptide", "macrocycl"]):
            modality = "Cyclic Peptide / Macrocycle"
        elif any(k in blob for k in ["sirna", "exosome", "igex", "aso", "antisense"]):
            modality = "RNAi / Exosome / Oligonucleotide"
        else:
            modality = "Other / Combination / Observational"

        rows.append({
            "nct_id": nct,
            "title": title,
            "status": status,
            "phase": phases,
            "start_date": start_date,
            "enrollment": enrollment,
            "sponsor": sponsor,
            "is_pdac_relevant": is_pdac,
            "modality": modality,
            "conditions": conditions[:220],
            "interventions": interventions[:280],
        })
    return rows


WHITESPACE_TOPICS = [
    {
        "topic_id": "WS01",
        "topic_en": "G12D/Y96D & H95Q Double-Mutant Resistance Binders",
        "topic_tr": "G12D/Y96D ve H95Q Çift-Mutant Direnç Araştırmaları",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("Y96D" OR "R68S" OR "H95Q" OR "H95D")',
        "broad_ct_query": 'KRAS pancreatic (Y96D OR R68S OR H95Q OR "secondary mutation")',
        "trial_keywords": ["y96d", "r68s", "h95", "acquired resistance", "post-mrtx"],
        "modality_family": "Switch-I/II & Tri-Complex",
    },
    {
        "topic_id": "WS02",
        "topic_en": "KRAS G12D + BET / Acetylation Epigenetic Resistance Combo",
        "topic_tr": "KRAS G12D + BET / Asetilasyon Epigenetik Direnç Kombinasyonu",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D" OR "MRTX1133") AND ("BET inhibitor" OR "BRD4" OR "EP300" OR "acetylation") AND pancreatic',
        "broad_ct_query": "KRAS pancreatic (BET OR BRD4 OR EP300 OR inobrodib OR pelabresib)",
        "trial_keywords": ["bet inhibitor", "ep300", "inobrodib", "pelabresib", "ccs1477", "brd4"],
        "modality_family": "Epigenetic Combo",
    },
    {
        "topic_id": "WS03",
        "topic_en": "KRAS G12D + YAP/TEAD Hippo Bypass Blockade in PDAC",
        "topic_tr": "PDAC'ta KRAS G12D + YAP/TEAD Hippo Kaçış Yolu Blokajı",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D" OR "MRTX1133") AND ("TEAD" OR "YAP1") AND pancreatic',
        "broad_ct_query": "KRAS pancreatic (TEAD OR YAP1 OR VT3989 OR IAG933)",
        "trial_keywords": ["tead", "vt3989", "iag933", "yap1", "hippo"],
        "modality_family": "Synthetic-Lethal Combo",
    },
    {
        "topic_id": "WS04",
        "topic_en": "Switch-I/II Groove-Anchored PROTAC Concept (BI-2852 Class)",
        "topic_tr": "Switch-I/II Oluğu Çapalı PROTAC Kavramı (BI-2852 Sınıfı)",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND "PROTAC" AND ("BI-2852" OR "Switch I/II" OR "Switch-I/II")',
        "broad_ct_query": 'KRAS pancreatic ("BI-2852" OR "Switch-I/II")',
        "trial_keywords": ["bi-2852", "switch-i/ii"],
        "modality_family": "PROTAC (Early Concept)",
    },
    {
        "topic_id": "WS05",
        "topic_en": "Covalent Asp12 Electrophile Tri-Complex (ON-State)",
        "topic_tr": "Kovalent Asp12 Elektrofilik Tri-Kompleks (ON-Durumu)",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("covalent" AND ("Asp12" OR "aspartate"))',
        "broad_ct_query": "KRAS G12D (RMC-9805 OR zoldonrasib OR covalent)",
        "trial_keywords": ["rmc-9805", "zoldonrasib", "covalent"],
        "modality_family": "Covalent / Tri-Complex",
    },
    {
        "topic_id": "WS06",
        "topic_en": "KRAS G12D + Autophagy / ULK1-2 (Note: Prior Mixed/Negative HCQ PDAC RCTs)",
        "topic_tr": "KRAS G12D + Otofaji / ULK1-2 (Not: Önceki HCQ PDAC Çalışmaları Karışık/Negatif)",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("autophagy" OR "ULK1" OR "hydroxychloroquine") AND pancreatic',
        "broad_ct_query": "KRAS pancreatic (hydroxychloroquine OR autophagy OR ULK1 OR DCC-3116)",
        "trial_keywords": ["hydroxychloroquine", "ulk1", "dcc-3116", "autophagy", "chloroquine"],
        "modality_family": "Metabolic / Autophagy",
    },
    {
        "topic_id": "WS07",
        "topic_en": "KRAS G12D + Ferroptosis / System xc- Sensitization",
        "topic_tr": "KRAS G12D + Ferroptoz / Sistem xc- Duyarlılaştırma",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("ferroptosis" OR "SLC7A11" OR "GPX4") AND pancreatic',
        "broad_ct_query": "KRAS pancreatic (ferroptosis OR sulfasalazine OR SLC7A11)",
        "trial_keywords": ["ferroptosis", "sulfasalazine", "slc7a11", "gpx4"],
        "modality_family": "Metabolic / Ferroptosis",
    },
    {
        "topic_id": "WS08",
        "topic_en": "Oral Macrocyclic Peptide RAS Inhibitors (LUNA18 Class)",
        "topic_tr": "Oral Makrosiklik Peptit RAS İnhibitörleri (LUNA18 Sınıfı)",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("cyclic peptide" OR "macrocyclic peptide" OR "LUNA18")',
        "broad_ct_query": "KRAS (LUNA18 OR macrocyclic peptide)",
        "trial_keywords": ["luna18", "macrocyclic", "cyclic peptide"],
        "modality_family": "Cyclic Peptide / Macrocycle",
    },
    {
        "topic_id": "WS09",
        "topic_en": "KRAS G12D + Stromal CAF / FAK Desmoplasia Co-Targeting",
        "topic_tr": "KRAS G12D + Stromal CAF / FAK Desmoplazi Eş-Hedefleme",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("FAK" OR "desmoplasia" OR "stromal") AND ("MRTX1133" OR "inhibitor") AND pancreatic',
        "broad_ct_query": "KRAS pancreatic (defactinib OR FAK inhibitor)",
        "trial_keywords": ["defactinib", "fak", "stroma", "hyaluronidase"],
        "modality_family": "Microenvironment Combo",
    },
    {
        "topic_id": "WS10",
        "topic_en": "KRAS G12D + EGFR / Pan-ERBB Feedback Blockade",
        "topic_tr": "KRAS G12D + EGFR / Pan-ERBB Geri Bildirim Blokajı",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("cetuximab" OR "afatinib" OR "EGFR") AND ("MRTX1133" OR "inhibitor") AND pancreatic',
        "broad_ct_query": "KRAS pancreatic (cetuximab OR afatinib OR panitumumab OR EGFR)",
        "trial_keywords": ["cetuximab", "afatinib", "panitumumab", "egfr"],
        "modality_family": "Vertical RTK Combo",
    },
    {
        "topic_id": "WS11",
        "topic_en": "KRAS G12D + SHP2 / SOS1 Nucleotide-Exchange Blockade",
        "topic_tr": "KRAS G12D + SHP2 / SOS1 Nükleotid Değişim Blokajı",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("SHP2" OR "SOS1") AND pancreatic',
        "broad_ct_query": "KRAS pancreatic (SHP2 OR SOS1 OR TNO155 OR RMC-4630 OR BI 1701963)",
        "trial_keywords": ["shp2", "sos1", "tno155", "rmc-4630", "bi 1701963", "bi-1701963"],
        "modality_family": "Vertical MAPK Combo",
    },
    {
        "topic_id": "WS12",
        "topic_en": "KRAS G12D Targeted Protein Degraders (ASP3082 / ACBI3 Class)",
        "topic_tr": "KRAS G12D Hedefli Protein Yıkıcılar (ASP3082 / ACBI3 Sınıfı)",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("PROTAC" OR "degrader" OR "ASP3082" OR "ACBI3")',
        "broad_ct_query": "KRAS pancreatic (ASP3082 OR setidegrasib OR degrader OR PROTAC)",
        "trial_keywords": ["asp3082", "setidegrasib", "degrader", "protac", "pt0253"],
        "modality_family": "PROTAC / Degrader",
    },
    {
        "topic_id": "WS13",
        "topic_en": "KRAS G12D Tri-Complex ON-State Molecular Glues",
        "topic_tr": "KRAS G12D Tri-Kompleks ON-Durumu Moleküler Tutkalları",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("tri-complex" OR "tricomplex" OR "RMC-9805" OR "RMC-7977")',
        "broad_ct_query": "KRAS pancreatic (RMC-9805 OR zoldonrasib OR RMC-6236 OR daraxonrasib)",
        "trial_keywords": ["rmc-9805", "zoldonrasib", "rmc-6236", "daraxonrasib", "eras-0015"],
        "modality_family": "Tri-Complex / Molecular Glue",
    },
    {
        "topic_id": "WS14",
        "topic_en": "Non-Covalent Switch-II Small Molecules (MRTX1133 / INCB161734)",
        "topic_tr": "Kovalent-Olmayan Switch-II Küçük Moleküller (MRTX1133 / INCB161734)",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("MRTX1133" OR "HRS-4642" OR "INCB161734")',
        "broad_ct_query": "KRAS G12D (MRTX1133 OR HRS-4642 OR INCB161734 OR GFH375)",
        "trial_keywords": ["mrtx1133", "hrs-4642", "incb161734", "gfh375", "tsn1611", "qtx3034"],
        "modality_family": "Direct Small Molecule",
    },
    {
        "topic_id": "WS15",
        "topic_en": "KRAS G12D + Standard Chemotherapy (mFOLFIRINOX / Gem-NabP)",
        "topic_tr": "KRAS G12D + Standart Kemoterapi (mFOLFIRINOX / Gem-NabP)",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("FOLFIRINOX" OR "gemcitabine" OR "nab-paclitaxel") AND pancreatic',
        "broad_ct_query": "KRAS G12D (FOLFIRINOX OR gemcitabine OR nab-paclitaxel)",
        "trial_keywords": ["folfirinox", "gemcitabine", "nab-paclitaxel", "paclitaxel"],
        "modality_family": "Chemo Backbone Combo",
    },
    {
        "topic_id": "WS16",
        "topic_en": "KRAS G12D Neoantigen TCR-T & mRNA Vaccines in PDAC",
        "topic_tr": "PDAC'ta KRAS G12D Neoantijen TCR-T ve mRNA Aşıları",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("TCR" OR "vaccine" OR "ELI-002") AND pancreatic',
        "broad_ct_query": "KRAS G12D (vaccine OR ELI-002 OR TCR OR mRNA)",
        "trial_keywords": ["vaccine", "eli-002", "tcr", "t cell", "t-cell", "mrna"],
        "modality_family": "Immunotherapy / Vaccine",
    },
]


def query_epmc_count(query: str) -> int:
    # Fast PubMed E-utilities primary (reliable, sub-second) with Europe PMC fallback
    try:
        r = requests.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
            params={"db": "pubmed", "term": query, "retmode": "json", "retmax": 0},
            timeout=10,
        )
        if r.status_code == 200:
            cnt = int(r.json().get("esearchresult", {}).get("count", 0))
            time.sleep(0.35)
            return cnt
    except Exception:
        pass
    try:
        r = requests.get(
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
            params={"query": query, "format": "json", "pageSize": 1},
            timeout=8,
        )
        if r.status_code == 200:
            return int(r.json().get("hitCount", 0))
    except Exception:
        pass
    return 0


def query_broad_ct(query: str) -> tuple[int, list[str]]:
    url = "https://clinicaltrials.gov/api/v2/studies"
    try:
        r = requests.get(url, params={"query.term": query, "pageSize": 4, "countTotal": "true"}, timeout=20)
        if r.status_code == 200:
            d = r.json()
            ncts = [x["protocolSection"]["identificationModule"]["nctId"] for x in d.get("studies", [])[:3]]
            return int(d.get("totalCount", 0)), ncts
    except Exception:
        pass
    return 0, []


def main():
    print("=== [02] Dual-Scope ClinicalTrials.gov v2 & Europe PMC Query Audit ===")
    trials = fetch_all_kras_g12d_trials()
    df_trials = pd.DataFrame(trials)
    df_trials.to_csv(DATA_DIR / "clinical_trials_kras_g12d.csv", index=False)

    modality_counts = df_trials["modality"].value_counts().to_dict()
    status_counts = df_trials["status"].value_counts().to_dict()
    phase_counts = df_trials["phase"].value_counts().to_dict()
    pdac_count = int(df_trials["is_pdac_relevant"].sum())
    print(f"  Fetched {len(df_trials)} explicit 'KRAS G12D' trials ({pdac_count} PDAC/solid-tumor).")

    trial_blobs = [f"{r['title']} {r['interventions']} {r['conditions']}".lower() for r in trials]

    ws_rows = []
    for item in WHITESPACE_TOPICS:
        papers = query_epmc_count(item["epmc_query"])
        narrow_ncts = [
            trials[i]["nct_id"]
            for i, blob in enumerate(trial_blobs)
            if any(kw in blob for kw in item["trial_keywords"])
        ]
        n_narrow = len(narrow_ncts)
        n_broad, broad_ncts = query_broad_ct(item["broad_ct_query"])

        # Purely transparent query-sparsity index (0-100) accounting for BOTH narrow & broader trials
        # (Explicitly a keyword heuristic, not a comprehensive manual clinical audit)
        narrow_sparsity = math.exp(-0.25 * n_narrow)
        broad_sparsity = math.exp(-0.04 * min(80, n_broad))
        lit_sparsity = 1.0 / (1.0 + math.log1p(papers) / 4.5)
        gap_heuristic = round(100.0 * (0.45 * narrow_sparsity + 0.30 * broad_sparsity + 0.25 * lit_sparsity), 1)

        if n_narrow == 0 and n_broad <= 5:
            gap_tier = "Low Query Saturation (G12D=0, Broad<=5)"
        elif n_narrow == 0:
            gap_tier = "G12D-Specific Gap (Broader KRAS Trials Exist)"
        elif n_narrow <= 6:
            gap_tier = "Active Early G12D Clinical Space"
        else:
            gap_tier = "High G12D Clinical Saturation"

        ws_rows.append({
            "topic_id": item["topic_id"],
            "topic_en": item["topic_en"],
            "topic_tr": item["topic_tr"],
            "modality_family": item["modality_family"],
            "epmc_papers": papers,
            "narrow_g12d_trials": n_narrow,
            "broad_kras_pdac_trials": n_broad,
            "sample_g12d_ncts": "; ".join(narrow_ncts[:3]),
            "sample_broad_ncts": "; ".join(broad_ncts[:3]),
            "query_gap_heuristic": gap_heuristic,
            "gap_tier": gap_tier,
        })
        print(
            f"  {item['topic_id']}: papers={papers:4d} | G12D_trials={n_narrow:2d} | Broad_KRAS_PDAC={n_broad:3d} | "
            f"GapIdx={gap_heuristic:5.1f} [{gap_tier}]"
        )
        time.sleep(0.15)

    df_ws = pd.DataFrame(ws_rows).sort_values("query_gap_heuristic", ascending=False)
    df_ws.to_csv(DATA_DIR / "whitespace_matrix.csv", index=False)

    summary = {
        "total_kras_g12d_trials": len(df_trials),
        "pdac_relevant_trials": pdac_count,
        "modality_breakdown": modality_counts,
        "status_breakdown": status_counts,
        "phase_breakdown": phase_counts,
        "methodology_caveat": (
            "Keyword queries on ClinicalTrials.gov can miss studies registered under internal drug codes "
            "or broad 'KRAS-mutant solid tumor' descriptors; therefore BOTH narrow ('KRAS G12D') and "
            "broader ('KRAS pancreatic') counts are reported."
        ),
    }
    (DATA_DIR / "clinical_landscape_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("  Saved clinical_trials_kras_g12d.csv, clinical_landscape_summary.json, whitespace_matrix.csv.")


if __name__ == "__main__":
    main()
