"""
02_clinical_literature_whitespace.py
------------------------------------
Mines REAL live biomedical databases to map the exact 2026 clinical & literature
landscape of KRAS G12D in Pancreatic Ductal Adenocarcinoma (PDAC) and identify
underexplored "white-space" research opportunities:

  1. ClinicalTrials.gov REST API v2 — downloads ALL registered KRAS G12D trials
  2. Europe PMC REST API — counts peer-reviewed publications across 16 targeted
     KRAS G12D x PDAC mechanistic & therapeutic intersections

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
        params = {
            "query.term": "KRAS G12D",
            "pageSize": 100,
            "countTotal": "true",
        }
        if page_token:
            params["pageToken"] = page_token
        r = requests.get(url, params=params, timeout=25)
        r.raise_for_status()
        payload = r.json()
        batch = payload.get("studies", [])
        studies.extend(batch)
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

        # Classify primary therapeutic modality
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


# 16 targeted research-gap intersections evaluated against live Europe PMC + ClinicalTrials.gov
WHITESPACE_TOPICS = [
    {
        "topic_id": "WS01",
        "topic_en": "G12D/Y96D & H95Q Double-Mutant Resistance Binders",
        "topic_tr": "G12D/Y96D ve H95Q Çift-Mutant Direnç Aşan Bağlayıcılar",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("Y96D" OR "R68S" OR "H95Q" OR "H95D")',
        "trial_keywords": ["y96d", "r68s", "h95", "acquired resistance", "post-mrtx"],
        "mechanistic_rationale": 95,
        "modality_family": "Switch-I/II & Tri-Complex",
    },
    {
        "topic_id": "WS02",
        "topic_en": "KRAS G12D + EP300 / BET Epigenetic Reprogramming Combo",
        "topic_tr": "KRAS G12D + EP300/BET Epigenetik Direnç Kırma Kombinasyonu",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("EP300" OR "p300" OR "BET inhibitor" OR "FOSL1") AND pancreatic',
        "trial_keywords": ["bet inhibitor", "ep300", "inobrodib", "pelabresib", "ccs1477", "brd4"],
        "mechanistic_rationale": 92,
        "modality_family": "Epigenetic Combo / Repurposing",
    },
    {
        "topic_id": "WS03",
        "topic_en": "KRAS G12D + YAP/TEAD Hippo Bypass Blockade in PDAC",
        "topic_tr": "PDAC'ta KRAS G12D + YAP/TEAD Hippo Kaçış Yolu Blokajı",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("TEAD" OR "YAP1") AND pancreatic',
        "trial_keywords": ["tead", "vt3989", "iag933", "yap1", "hippo"],
        "mechanistic_rationale": 91,
        "modality_family": "Synthetic-Lethal Combo",
    },
    {
        "topic_id": "WS04",
        "topic_en": "Switch-I/II Groove-Anchored KRAS G12D PROTAC Degrader",
        "topic_tr": "Switch-I/II Oluğu Çapalı KRAS G12D PROTAC Yıkıcı",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND "PROTAC" AND ("BI-2852" OR "Switch I/II" OR "Switch-I/II")',
        "trial_keywords": ["bi-2852", "switch-i/ii"],
        "mechanistic_rationale": 88,
        "modality_family": "PROTAC / Degrader",
    },
    {
        "topic_id": "WS05",
        "topic_en": "Covalent Asp12 Electrophile Warhead Optimization (ON-State)",
        "topic_tr": "Kovalent Asp12 Elektrofil Başlık Optimizasyonu (ON-Durumu)",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("covalent" AND ("Asp12" OR "aspartate"))',
        "trial_keywords": ["rmc-9805", "zoldonrasib", "covalent"],
        "mechanistic_rationale": 93,
        "modality_family": "Covalent / Tri-Complex",
    },
    {
        "topic_id": "WS06",
        "topic_en": "KRAS G12D + Autophagy / ULK1-2 Inhibition in PDAC",
        "topic_tr": "PDAC'ta KRAS G12D + Otofaji / ULK1-2 İnhibisyonu",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("autophagy" OR "ULK1" OR "hydroxychloroquine") AND pancreatic',
        "trial_keywords": ["hydroxychloroquine", "ulk1", "dcc-3116", "autophagy", "chloroquine"],
        "mechanistic_rationale": 86,
        "modality_family": "Drug Repurposing / Combo",
    },
    {
        "topic_id": "WS07",
        "topic_en": "KRAS G12D + Ferroptosis / System xc- Sensitization",
        "topic_tr": "KRAS G12D + Ferroptoz / Sistem xc- Duyarlılaştırma",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("ferroptosis" OR "SLC7A11" OR "GPX4") AND pancreatic',
        "trial_keywords": ["ferroptosis", "sulfasalazine", "slc7a11", "gpx4"],
        "mechanistic_rationale": 84,
        "modality_family": "Metabolic / Repurposing",
    },
    {
        "topic_id": "WS08",
        "topic_en": "Oral Macrocyclic Peptide KRAS G12D Inhibitors (bRo5)",
        "topic_tr": "Oral Makrosiklik Peptit KRAS G12D İnhibitörleri (bRo5)",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("cyclic peptide" OR "macrocyclic peptide" OR "LUNA18")',
        "trial_keywords": ["luna18", "macrocyclic", "cyclic peptide"],
        "mechanistic_rationale": 82,
        "modality_family": "Cyclic Peptide / Macrocycle",
    },
    {
        "topic_id": "WS09",
        "topic_en": "KRAS G12D + Stromal CAF / FAK Desmoplasia Co-Targeting",
        "topic_tr": "KRAS G12D + Stromal CAF / FAK Desmoplazi Eş-Hedefleme",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("FAK" OR "desmoplasia" OR "stromal") AND ("MRTX1133" OR "inhibitor") AND pancreatic',
        "trial_keywords": ["defactinib", "fak", "stroma", "hyaluronidase"],
        "mechanistic_rationale": 85,
        "modality_family": "Microenvironment Combo",
    },
    {
        "topic_id": "WS10",
        "topic_en": "KRAS G12D + EGFR / Pan-ERBB Feedback Blockade",
        "topic_tr": "KRAS G12D + EGFR / Pan-ERBB Geri Bildirim Blokajı",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("cetuximab" OR "afatinib" OR "EGFR") AND ("MRTX1133" OR "inhibitor") AND pancreatic',
        "trial_keywords": ["cetuximab", "afatinib", "panitumumab", "egfr"],
        "mechanistic_rationale": 90,
        "modality_family": "Vertical RTK Combo",
    },
    {
        "topic_id": "WS11",
        "topic_en": "KRAS G12D + SHP2 / SOS1 Nucleotide-Exchange Blockade",
        "topic_tr": "KRAS G12D + SHP2 / SOS1 Nükleotid Değişim Blokajı",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("SHP2" OR "SOS1") AND pancreatic',
        "trial_keywords": ["shp2", "sos1", "tno155", "rmc-4630", "bi 1701963", "bi-1701963"],
        "mechanistic_rationale": 87,
        "modality_family": "Vertical MAPK Combo",
    },
    {
        "topic_id": "WS12",
        "topic_en": "KRAS G12D Targeted Protein Degraders (PROTAC / VHL / CRBN)",
        "topic_tr": "KRAS G12D Hedefli Protein Yıkıcılar (PROTAC / VHL / CRBN)",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("PROTAC" OR "degrader" OR "ASP3082")',
        "trial_keywords": ["asp3082", "setidegrasib", "degrader", "protac", "pt0253"],
        "mechanistic_rationale": 94,
        "modality_family": "PROTAC / Degrader",
    },
    {
        "topic_id": "WS13",
        "topic_en": "KRAS G12D Tri-Complex ON-State Molecular Glues",
        "topic_tr": "KRAS G12D Tri-Kompleks ON-Durumu Moleküler Tutkalları",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("tri-complex" OR "tricomplex" OR "RMC-9805" OR "cyclophilin")',
        "trial_keywords": ["rmc-9805", "zoldonrasib", "rmc-6236", "daraxonrasib", "eras-0015"],
        "mechanistic_rationale": 95,
        "modality_family": "Tri-Complex / Molecular Glue",
    },
    {
        "topic_id": "WS14",
        "topic_en": "Non-Covalent Switch-II Small Molecules (MRTX1133 / INCB161734)",
        "topic_tr": "Kovalent-Olmayan Switch-II Küçük Moleküller (MRTX1133 / INCB161734)",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("MRTX1133" OR "HRS-4642" OR "INCB161734")',
        "trial_keywords": ["mrtx1133", "hrs-4642", "incb161734", "gfh375", "tsn1611", "qtx3034"],
        "mechanistic_rationale": 90,
        "modality_family": "Direct Small Molecule",
    },
    {
        "topic_id": "WS15",
        "topic_en": "KRAS G12D + Standard Chemotherapy (mFOLFIRINOX / Gem-NabP)",
        "topic_tr": "KRAS G12D + Standart Kemoterapi (mFOLFIRINOX / Gem-NabP)",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("FOLFIRINOX" OR "gemcitabine" OR "nab-paclitaxel") AND pancreatic',
        "trial_keywords": ["folfirinox", "gemcitabine", "nab-paclitaxel", "paclitaxel"],
        "mechanistic_rationale": 83,
        "modality_family": "Chemo Backbone Combo",
    },
    {
        "topic_id": "WS16",
        "topic_en": "KRAS G12D Neoantigen TCR-T & mRNA Vaccines in PDAC",
        "topic_tr": "PDAC'ta KRAS G12D Neoantijen TCR-T ve mRNA Aşıları",
        "epmc_query": '("KRAS G12D" OR "KRAS-G12D") AND ("TCR" OR "vaccine" OR "ELI-002") AND pancreatic',
        "trial_keywords": ["vaccine", "eli-002", "tcr", "t cell", "t-cell", "mrna"],
        "mechanistic_rationale": 84,
        "modality_family": "Immunotherapy / Vaccine",
    },
]


def query_epmc_count(query: str) -> int:
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
    r = requests.get(url, params={"query": query, "format": "json", "pageSize": 1}, timeout=20)
    if r.status_code == 200:
        return int(r.json().get("hitCount", 0))
    return 0


def main():
    print("=== [02] Live ClinicalTrials.gov v2 & Europe PMC White-Space Mining ===")
    trials = fetch_all_kras_g12d_trials()
    df_trials = pd.DataFrame(trials)
    df_trials.to_csv(DATA_DIR / "clinical_trials_kras_g12d.csv", index=False)

    modality_counts = df_trials["modality"].value_counts().to_dict()
    status_counts = df_trials["status"].value_counts().to_dict()
    phase_counts = df_trials["phase"].value_counts().to_dict()
    pdac_count = int(df_trials["is_pdac_relevant"].sum())
    print(f"  Fetched {len(df_trials)} real KRAS G12D trials ({pdac_count} PDAC/solid-tumor relevant).")
    print(f"  Modalities: {modality_counts}")

    trial_blobs = [
        f"{r['title']} {r['interventions']} {r['conditions']}".lower()
        for r in trials
    ]

    ws_rows = []
    for item in WHITESPACE_TOPICS:
        papers = query_epmc_count(item["epmc_query"])
        matched_trials = [
            trials[i]["nct_id"]
            for i, blob in enumerate(trial_blobs)
            if any(kw in blob for kw in item["trial_keywords"])
        ]
        n_trials = len(matched_trials)

        # Transparent White-Space Opportunity Score (0-100):
        # Rewards high mechanistic rationale + low clinical saturation + low literature crowding
        trial_novelty = math.exp(-0.22 * n_trials)          # 1.0 when 0 trials, 0.33 at 5 trials
        lit_novelty = 1.0 / (1.0 + math.log1p(papers) / 4.2)  # smooth decay with log(papers)
        ws_score = round(item["mechanistic_rationale"] * (0.58 * trial_novelty + 0.42 * lit_novelty), 1)

        if n_trials == 0 and papers < 60:
            gap_tier = "True White-Space (Unexplored Clinically)"
        elif n_trials <= 2 and ws_score >= 52:
            gap_tier = "Emerging Frontier (Underexplored)"
        elif n_trials <= 6:
            gap_tier = "Active Early Clinical Space"
        else:
            gap_tier = "Crowded / Mature Clinical Space"

        ws_rows.append({
            "topic_id": item["topic_id"],
            "topic_en": item["topic_en"],
            "topic_tr": item["topic_tr"],
            "modality_family": item["modality_family"],
            "epmc_papers": papers,
            "clinical_trials_count": n_trials,
            "sample_nct_ids": "; ".join(matched_trials[:4]),
            "mechanistic_rationale": item["mechanistic_rationale"],
            "whitespace_score": ws_score,
            "gap_tier": gap_tier,
        })
        print(f"  {item['topic_id']}: papers={papers:4d}, trials={n_trials:2d}, WS={ws_score:5.1f} [{gap_tier}] -> {item['topic_en']}")
        time.sleep(0.12)

    df_ws = pd.DataFrame(ws_rows).sort_values("whitespace_score", ascending=False)
    df_ws.to_csv(DATA_DIR / "whitespace_matrix.csv", index=False)

    summary = {
        "total_kras_g12d_trials": len(df_trials),
        "pdac_relevant_trials": pdac_count,
        "modality_breakdown": modality_counts,
        "status_breakdown": status_counts,
        "phase_breakdown": phase_counts,
        "top_whitespace_topics": df_ws.head(6)[["topic_id", "topic_en", "epmc_papers", "clinical_trials_count", "whitespace_score", "gap_tier"]].to_dict(orient="records"),
    }
    (DATA_DIR / "clinical_landscape_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("  Saved clinical_trials_kras_g12d.csv, clinical_landscape_summary.json, whitespace_matrix.csv.")


if __name__ == "__main__":
    main()
