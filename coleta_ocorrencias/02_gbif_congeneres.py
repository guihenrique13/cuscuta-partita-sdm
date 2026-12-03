"""Baixa ocorrências GBIF das espécies congêneres presentes na árvore filogenética (rbcL).

Mesma API do script 01, aplicada a uma lista de espécies.
"""
import json
import time
import urllib.parse
import urllib.request

import os

# raiz do repositório (pasta acima de coleta_ocorrencias/), independe do diretório atual
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

OUT_DIR = ROOT + "/data/external/gbif/congeneres"
os.makedirs(OUT_DIR, exist_ok=True)

SPECIES = [
    "Cuscuta reflexa",
    "Cuscuta europaea",
    "Cuscuta gronovii",
    "Cuscuta longiloba",
    "Cuscuta werdermannii",
    "Cuscuta incurvata",
    "Cuscuta xanthochortos",
    "Cuscuta corniculata",
    "Cuscuta platyloba",
]


def match_taxon_key(name):
    q = urllib.parse.quote(name)
    url = f"https://api.gbif.org/v1/species/match?name={q}"
    with urllib.request.urlopen(url) as r:
        return json.load(r)


def download_occurrences(taxon_key, limit=300, max_records=3000):
    records = []
    offset = 0
    while True:
        url = (
            f"https://api.gbif.org/v1/occurrence/search"
            f"?taxonKey={taxon_key}&limit={limit}&offset={offset}"
        )
        with urllib.request.urlopen(url) as r:
            data = json.load(r)
        records.extend(data["results"])
        offset += limit
        if data["endOfRecords"] or offset >= data["count"] or offset > max_records:
            break
        time.sleep(0.2)
    return records


if __name__ == "__main__":
    all_data = {}
    for sp in SPECIES:
        match = match_taxon_key(sp)
        key = match["usageKey"]
        canon = match["canonicalName"]
        records = download_occurrences(key)
        all_data[canon] = records
        print(canon, "key", key, "->", len(records), "registros")
        time.sleep(0.2)

    with open(f"{OUT_DIR}/congeneres_gbif_raw.json", "w") as f:
        json.dump(all_data, f, ensure_ascii=False)
