"""Consolida os dados de todas as fontes (GBIF, iDigBio, iNaturalist, coleta
própria, EPPO, GenBank) em um único CSV com coluna `source` indicando a
origem de cada registro, e `record_url`/`citation` para referência do
registro individual.

Rodar depois dos scripts 01-06.
"""
import csv
import json

import os

# raiz do repositório (pasta acima de coleta_ocorrencias/), independe do diretório atual
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

GBIF_DIR = ROOT + "/data/external/gbif"
OTHER_DIR = ROOT + "/data/external/other_dbs"
EPPO_DIR = ROOT + "/data/external/eppo"
OUT_FILE = ROOT + "/data/processed/cuscuta_dados_geral.csv"

OWN_COLLECTION_POINTS = [
    {"ponto": "P1", "lat": -18.18333, "lon": -43.61889, "alt": 1080},
    {"ponto": "P2", "lat": -18.14917, "lon": -43.61444, "alt": 1040},
    {"ponto": "P3", "lat": -18.19111, "lon": -43.60778, "alt": 990},
    {"ponto": "P4", "lat": -18.14139, "lon": -43.62472, "alt": 990},
    {"ponto": "P5", "lat": -18.18703, "lon": -43.59931, "alt": 1200},
]

FIELDNAMES = ["species", "source", "lat", "lon", "country", "locality", "year",
              "extra", "record_url", "citation"]

rows = []


def add(species, source, lat=None, lon=None, country=None, locality=None, year=None,
        extra=None, record_url=None, citation=None):
    rows.append({
        "species": species, "source": source, "lat": lat, "lon": lon,
        "country": country, "locality": locality, "year": year, "extra": extra,
        "record_url": record_url, "citation": citation,
    })


def gbif_citation(r):
    recorder = r.get("recordedBy") or r.get("rightsHolder") or "coletor não informado"
    dataset = r.get("datasetName") or "dataset GBIF"
    inst = r.get("institutionCode") or ""
    cat = r.get("catalogNumber") or ""
    parts = [recorder]
    if inst or cat:
        parts.append(f"{inst} {cat}".strip())
    parts.append(f"{dataset} via GBIF.org")
    return " | ".join(p for p in parts if p)


def gbif_url(r):
    gid = r.get("gbifID")
    return f"https://www.gbif.org/occurrence/{gid}" if gid else (r.get("references") or r.get("occurrenceID"))


def merge():
    # 1. C. partita - GBIF
    gbif_raw = json.load(open(f"{GBIF_DIR}/cuscuta_partita_gbif_raw.json"))
    for r in gbif_raw:
        add("Cuscuta partita", "GBIF", r.get("decimalLatitude"), r.get("decimalLongitude"),
            r.get("country"), r.get("locality"), r.get("year"), r.get("basisOfRecord"),
            gbif_url(r), gbif_citation(r))

    # 2. C. partita - iDigBio (usa o JSON bruto para ter uuid/instituição/coletor completos)
    idig_raw = json.load(open(f"{OTHER_DIR}/idigbio_raw.json"))
    for r in idig_raw["items"]:
        idx = r.get("indexTerms", {})
        d = r.get("data", {})
        uuid = r.get("uuid")
        inst = idx.get("institutioncode") or ""
        coll = idx.get("collectioncode") or ""
        cat = idx.get("catalognumber") or ""
        recorder = d.get("dwc:recordedBy") or "coletor não informado"
        citation = f"{recorder} | {inst} {coll} {cat}".strip() + " via iDigBio.org"
        url = f"https://portal.idigbio.org/portal/records/{uuid}" if uuid else None
        gp = idx.get("geopoint")
        add("Cuscuta partita", "iDigBio", gp.get("lat") if gp else None, gp.get("lon") if gp else None,
            idx.get("country"), idx.get("locality"), idx.get("year"), inst, url, citation)

    # 3. C. partita - iNaturalist (usa o JSON bruto para ter uri/user/id)
    inat_raw = json.load(open(f"{OTHER_DIR}/inaturalist_cuscuta_partita_raw.json"))
    for r in inat_raw["results"]:
        gj = r.get("geojson")
        coords = gj["coordinates"] if gj else [None, None]
        yr = (r.get("observed_on") or "")[:4] or None
        user = r.get("user", {}).get("login", "observador não informado")
        citation = f"{user} | iNaturalist observation {r['id']}"
        add("Cuscuta partita", "iNaturalist", coords[1], coords[0], None, r.get("place_guess"),
            yr, r.get("quality_grade"), r.get("uri"), citation)

    # 4. Congêneres - GBIF
    cong_raw = json.load(open(f"{GBIF_DIR}/congeneres/congeneres_gbif_raw.json"))
    for sp, records in cong_raw.items():
        for r in records:
            add(sp, "GBIF", r.get("decimalLatitude"), r.get("decimalLongitude"),
                r.get("country"), r.get("locality"), r.get("year"), r.get("basisOfRecord"),
                gbif_url(r), gbif_citation(r))

    # 5. Coleta própria
    for p in OWN_COLLECTION_POINTS:
        add("Cuscuta partita", "coleta_propria", p["lat"], p["lon"], "Brazil",
            "Parque Estadual do Biribiri, Diamantina/MG", None,
            f"ponto {p['ponto']}, alt {p['alt']}m", None,
            "Dado primário deste projeto (coleta de campo, não publicado em banco externo)")

    # 6. EPPO - status regulatório (sem coordenada)
    with open(f"{EPPO_DIR}/eppo_categorization_summary.csv") as f:
        for row in csv.DictReader(f):
            add(row["species"], "EPPO", None, None, row.get("country"), None,
                row.get("year_add"), row.get("qlist_label"),
                f"https://gd.eppo.int/taxon/{row['eppocode']}",
                f"EPPO Global Database, código {row['eppocode']}, status: "
                f"{row.get('qlist_label')} ({row.get('country')}, {row.get('year_add')})")

    # 7. GenBank vouchers
    with open(ROOT + "/data/external/genbank_vouchers_summary.csv") as f:
        for row in csv.DictReader(f):
            lat = lon = None
            if row.get("lat_lon"):
                parts = row["lat_lon"].split()
                try:
                    lat = float(parts[0]) * (1 if parts[1] == "N" else -1)
                    lon = float(parts[2]) * (1 if parts[3] == "E" else -1)
                except (IndexError, ValueError):
                    pass
            citation = (f"{row.get('collected_by') or 'coletor não informado'} | "
                        f"voucher {row.get('specimen_voucher') or 's.n.'} | GenBank {row['accession']}")
            add(row["organism"], "GenBank", lat, lon, row.get("country") or None,
                row.get("specimen_voucher"), row.get("collection_date"), row["accession"],
                f"https://www.ncbi.nlm.nih.gov/nuccore/{row['accession']}", citation)


if __name__ == "__main__":
    merge()
    with open(OUT_FILE, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDNAMES)
        w.writeheader()
        w.writerows(rows)

    print("total de linhas:", len(rows))
    from collections import Counter
    print(Counter(r["source"] for r in rows))
