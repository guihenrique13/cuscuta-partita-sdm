"""Busca metadado de voucher/coletor/coordenada dos acessos GenBank usados no BLAST (rbcL).

API: NCBI E-utilities (efetch), sem autenticação necessária para uso leve
(respeitar ~3 req/s).
"""
import csv
import re
import time
import urllib.request

import os

# raiz do repositório (pasta acima de coleta_ocorrencias/), independe do diretório atual
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

OUT_DIR = ROOT + "/data/external"
os.makedirs(OUT_DIR, exist_ok=True)

# accessions dos top hits do BLAST (results/identidade/blast_top_hits.csv)
ACCESSIONS = [
    "KJ436699", "KJ436739", "KJ436628", "KJ436662", "KJ436601", "KJ436736",
    "NC_073579", "KJ436732", "AJ320209", "EU883478", "MT998853", "KJ436718",
    "PP796631", "PQ585822", "KJ436610", "KJ436622", "MH780079", "KJ436740",
    "NC_073571", "EU330272", "OL752638", "KJ436684", "KJ436681", "KJ436636",
    "KJ436649",
]


def fetch_genbank_text(accession):
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=nuccore&id={accession}&rettype=gb&retmode=text"
    )
    with urllib.request.urlopen(url, timeout=20) as r:
        return r.read().decode("utf-8", errors="replace")


def grab(pattern, text):
    m = re.search(pattern, text)
    return m.group(1).strip() if m else ""


if __name__ == "__main__":
    results = []
    for acc in ACCESSIONS:
        text = fetch_genbank_text(acc)
        with open(f"{OUT_DIR}/genbank_vouchers/{acc}.gb", "w") as f:
            f.write(text)

        row = {
            "accession": acc,
            "organism": grab(r"ORGANISM\s+(.+)", text),
            "country": grab(r'/country="([^"]+)"', text),
            "lat_lon": grab(r'/lat_lon="([^"]+)"', text),
            "specimen_voucher": grab(r'/specimen_voucher="([^"]+)"', text),
            "isolate": grab(r'/isolate="([^"]+)"', text),
            "collected_by": grab(r'/collected_by="([^"]+)"', text),
            "collection_date": grab(r'/collection_date="([^"]+)"', text),
        }
        results.append(row)
        print(acc, "|", row["organism"], "|", row["specimen_voucher"])
        time.sleep(0.4)

    with open(f"{OUT_DIR}/genbank_vouchers_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(results[0].keys()))
        w.writeheader()
        w.writerows(results)
