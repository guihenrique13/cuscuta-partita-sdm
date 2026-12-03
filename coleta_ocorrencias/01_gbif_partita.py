"""Baixa todas as ocorrências de Cuscuta partita no GBIF via API REST.

API: https://www.gbif.org/developer/occurrence
Sem autenticação necessária.
"""
import json
import time
import urllib.request

import os

# raiz do repositório (pasta acima de coleta_ocorrencias/), independe do diretório atual
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

OUT_DIR = ROOT + "/data/external/gbif"
os.makedirs(OUT_DIR, exist_ok=True)
SPECIES_NAME = "Cuscuta partita"


def match_taxon_key(name):
    url = f"https://api.gbif.org/v1/species/match?name={name.replace(' ', '%20')}"
    with urllib.request.urlopen(url) as r:
        data = json.load(r)
    print(name, "->", data.get("usageKey"), data.get("scientificName"), data.get("matchType"))
    return data["usageKey"]


def download_occurrences(taxon_key, limit=300):
    all_records = []
    offset = 0
    while True:
        url = (
            f"https://api.gbif.org/v1/occurrence/search"
            f"?taxonKey={taxon_key}&limit={limit}&offset={offset}"
        )
        with urllib.request.urlopen(url) as r:
            data = json.load(r)
        all_records.extend(data["results"])
        offset += limit
        if data["endOfRecords"] or offset >= data["count"]:
            break
        time.sleep(0.3)
    return all_records


if __name__ == "__main__":
    taxon_key = match_taxon_key(SPECIES_NAME)
    records = download_occurrences(taxon_key)
    print("total baixado:", len(records))

    with open(f"{OUT_DIR}/cuscuta_partita_gbif_raw.json", "w") as f:
        json.dump(records, f, ensure_ascii=False, indent=1)
