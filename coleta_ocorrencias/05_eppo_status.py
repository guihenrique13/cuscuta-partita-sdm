"""Consulta status regulatório (quarentena/praga) das espécies de Cuscuta no EPPO Global Database.

API v2: https://data.eppo.int/apis/GDAPI  (spec: https://api.eppo.int/gd/v2/eppo_api_gd_v2.yml)
Autenticação: header X-Api-Key (gerar chave gratuita em https://data.eppo.int).

EPPO não fornece coordenada geográfica de ocorrência pontual — apenas status
regulatório por país (categorization). Não confundir com banco de ocorrência.
"""
import csv
import json
import os
import urllib.parse
import urllib.request

import os

# raiz do repositório (pasta acima de coleta_ocorrencias/), independe do diretório atual
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

OUT_DIR = ROOT + "/data/external/eppo"
BASE_URL = "https://api.eppo.int/gd/v2"

# defina a variável de ambiente EPPO_API_KEY antes de rodar, ex:
#   export EPPO_API_KEY="sua_chave_aqui"
API_KEY = os.environ.get("EPPO_API_KEY", "")

SPECIES = [
    "Cuscuta partita",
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


def _get(path, params=None):
    url = f"{BASE_URL}{path}"
    if params:
        url += "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"X-Api-Key": API_KEY})
    with urllib.request.urlopen(req) as r:
        return json.load(r)


def search_eppo_code(name):
    """Busca exata (searchMode=1) do EPPO Code para um nome científico."""
    results = _get("/tools/search", {"keyword": name, "searchMode": 1})
    return results[0]["eppocode"] if results else None


def get_categorization(eppocode):
    return _get(f"/taxons/taxon/{eppocode}/categorization")


if __name__ == "__main__":
    if not API_KEY:
        raise SystemExit("defina EPPO_API_KEY antes de rodar este script")

    os.makedirs(OUT_DIR, exist_ok=True)
    rows = []
    for sp in SPECIES:
        code = search_eppo_code(sp)
        if not code:
            print(sp, "-> não encontrado no EPPO")
            continue
        cat = get_categorization(code)
        if not cat:
            rows.append({"species": sp, "eppocode": code, "country": None,
                         "qlist_label": None, "year_add": None})
        for c in cat:
            rows.append({
                "species": sp, "eppocode": code, "country": c["country_name"],
                "qlist_label": c["qlist_label"], "year_add": c["year_add"],
            })
        print(sp, "->", code, "|", len(cat), "registros de categorização")

    with open(f"{OUT_DIR}/eppo_categorization_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["species", "eppocode", "country", "qlist_label", "year_add"])
        w.writeheader()
        w.writerows(rows)
