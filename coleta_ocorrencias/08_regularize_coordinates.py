"""Preenche coordenadas faltantes no CSV mestre usando país + localidade.

Estratégia, em ordem de preferência:
  1. Coordenada original do banco de dados (mantida).
  2. Geocodificação por texto via Nominatim/OpenStreetMap (locality + country).
  3. Centroide do país (Natural Earth 1:50m), quando a geocodificação falha
     ou só existe o país (sem locality).
  4. Sem coordenada disponível -> linha marcada `sem_dado`, mantida no CSV
     mas sem lat/lon.

Cada linha ganha a coluna `coord_source` explicando a origem/precisão da
coordenada. NUNCA tratar 'centroide_pais' como local exato -- é só uma
aproximação para fins de mapa geral.

Nominatim tem limite de 1 req/s (uso justo, sem chave) -- respeitado com
sleep(1.1). Para 1000+ localidades isso leva ~20-30 min; rodar em background.
"""
import csv
import json
import os
import time
import urllib.parse
import urllib.request

import os

# raiz do repositório (pasta acima de coleta_ocorrencias/), independe do diretório atual
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

MASTER = ROOT + "/data/processed/cuscuta_dados_geral.csv"
OUT = ROOT + "/data/processed/cuscuta_dados_geral_regularizado.csv"
CACHE_FILE = ROOT + "/data/processed/.nominatim_cache.json"
CENTROIDS_FILE = ROOT + "/data/external/country_centroids.json"

COUNTRY_ALIASES = {
    "brazil": "Brazil",
    "brasil": "Brazil",
    "unknown or invalid": None,
}


def load_cache():
    if os.path.exists(CACHE_FILE):
        return json.load(open(CACHE_FILE))
    return {}


def nominatim_geocode(query, cache):
    if query in cache:
        return cache[query], True
    url = "https://nominatim.openstreetmap.org/search?" + urllib.parse.urlencode({
        "q": query, "format": "json", "limit": 1,
    })
    req = urllib.request.Request(
        url, headers={"User-Agent": "CuscutaResearch/1.0 (contato do projeto)"}
    )
    try:
        with urllib.request.urlopen(req, timeout=15) as r:
            data = json.load(r)
        result = (float(data[0]["lat"]), float(data[0]["lon"])) if data else None
    except Exception:
        result = None
    cache[query] = result
    return result, False


def regularize():
    centroids = json.load(open(CENTROIDS_FILE))
    cache = load_cache()
    rows = list(csv.DictReader(open(MASTER)))

    processed = 0
    for row in rows:
        if row["lat"] and row["lon"]:
            row["coord_source"] = "original"
            continue

        country = row["country"] or ""
        country_norm = COUNTRY_ALIASES.get(country.lower(), country) if country.lower() in COUNTRY_ALIASES else country
        locality = row["locality"] or ""

        if locality:
            query = f"{locality}, {country_norm}" if country_norm else locality
            res, from_cache = nominatim_geocode(query, cache)
            if res:
                row["lat"], row["lon"] = res
                row["coord_source"] = "nominatim_locality"
            elif country_norm and country_norm in centroids:
                row["lat"], row["lon"] = centroids[country_norm]
                row["coord_source"] = "centroide_pais_fallback"
            else:
                row["coord_source"] = "sem_dado"
            processed += 1
            if processed % 50 == 0:
                json.dump(cache, open(CACHE_FILE, "w"))
                print(f"processados {processed} geocode calls")
            if not from_cache:
                time.sleep(1.1)  # limite de uso justo do Nominatim: 1 req/s
        elif country_norm and country_norm in centroids:
            row["lat"], row["lon"] = centroids[country_norm]
            row["coord_source"] = "centroide_pais"
        else:
            row["coord_source"] = "sem_dado"

    json.dump(cache, open(CACHE_FILE, "w"))

    fieldnames = list(rows[0].keys())
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)

    print("concluído ->", OUT)


if __name__ == "__main__":
    regularize()
