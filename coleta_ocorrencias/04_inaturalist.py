"""Baixa observações de Cuscuta partita no iNaturalist.

API: https://api.inaturalist.org/v1/docs/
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


def find_taxon_id(name):
    q = urllib.parse.quote(name)
    url = f"https://api.inaturalist.org/v1/taxa?q={q}"
    with urllib.request.urlopen(url) as r:
        data = json.load(r)
    for res in data["results"]:
        if res["rank"] == "species":
            return res["id"]
    return None


def get_observations(taxon_id, per_page=200):
    url = f"https://api.inaturalist.org/v1/observations?taxon_id={taxon_id}&per_page={per_page}"
    with urllib.request.urlopen(url) as r:
        return json.load(r)


if __name__ == "__main__":
    taxon_id = find_taxon_id(SPECIES_NAME)
    print("taxon_id:", taxon_id)

    data = get_observations(taxon_id)
    print("total_results:", data["total_results"])

    with open(f"{OUT_DIR}/inaturalist_cuscuta_partita_raw.json", "w") as f:
        json.dump(data, f, ensure_ascii=False, indent=1)

    rows = []
    for r in data["results"]:
        gj = r.get("geojson")
        coords = gj["coordinates"] if gj else [None, None]
        rows.append({
            "id": r["id"],
            "place_guess": r.get("place_guess"),
            "observed_on": r.get("observed_on"),
            "lon": coords[0],
            "lat": coords[1],
            "quality_grade": r.get("quality_grade"),
            "user_login": r.get("user", {}).get("login"),
            "uri": r.get("uri"),
        })

    with open(f"{OUT_DIR}/inaturalist_cuscuta_partita.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print("salvo:", len(rows), "registros")
