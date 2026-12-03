"""Baixa ocorrências de Cuscuta partita no iDigBio (Integrated Digitized Biocollections).

API: https://github.com/idigbio/idigbio-search-api/wiki
Sem autenticação necessária.
"""
import csv
import json
import urllib.parse
import urllib.request

import os

# raiz do repositório (pasta acima de coleta_ocorrencias/), independe do diretório atual
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

OUT_DIR = ROOT + "/data/external/other_dbs"
os.makedirs(OUT_DIR, exist_ok=True)
SPECIES_NAME = "Cuscuta partita"


def search_records(scientific_name, limit=1000):
    rq = json.dumps({"scientificname": scientific_name})
    q = urllib.parse.quote(rq)
    url = f"https://search.idigbio.org/v2/search/records/?rq={q}&limit={limit}"
    with urllib.request.urlopen(url) as r:
        return json.load(r)


if __name__ == "__main__":
    data = search_records(SPECIES_NAME)
    print("total encontrado:", data["itemCount"])

    with open(f"{OUT_DIR}/idigbio_raw.json", "w") as f:
        json.dump(data, f, ensure_ascii=False)

    rows = []
    for r in data["items"]:
        d = r.get("data", {})
        idx = r.get("indexTerms", {})
        gp = idx.get("geopoint")
        rows.append({
            "uuid": r.get("uuid"),
            "scientificname": idx.get("scientificname"),
            "country": idx.get("country"),
            "stateprovince": idx.get("stateprovince"),
            "locality": idx.get("locality"),
            "lat": gp.get("lat") if gp else None,
            "lon": gp.get("lon") if gp else None,
            "year": idx.get("year"),
            "institutioncode": idx.get("institutioncode"),
            "recordedby": d.get("dwc:recordedBy"),
        })

    with open(f"{OUT_DIR}/idigbio_cuscuta_partita.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print("salvo:", len(rows), "registros")
