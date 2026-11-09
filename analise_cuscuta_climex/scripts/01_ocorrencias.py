"""Limpa as ocorrências de Cuscuta partita e separa calibração (Brasil) e
validação (fora do Brasil: Colômbia, Venezuela, Curaçao), no mesmo espírito
de Silva et al. (2017), que reservaram a região andina só para validação.

Regras de limpeza:
- só coordenadas originais (sem georreferenciamento por centroide/Nominatim);
- remove lat/lon = 0 e duplicatas (arredondado a 3 casas);
- corrige registro iDigBio com lat/lon invertidos (Parnamirim-PE: -39.6, -8.1);
- remove registros cuja localidade é só o nome do país (centroide disfarçado)
  e o registro de Paraguaná (Venezuela) com coordenada caindo na Bolívia;
- remove as cópias HUEFS (catálogo HUEFS000…) que têm gêmeo UEFS: na
  publicação do HUEFS no GBIF a latitude está corrompida (ex.: Canudos UEFS
  60864 em -9,92 vs. HUEFS00060864 em -9,02);
- acrescenta dados/ocorrencias_suplementares.csv (speciesLink, GBIF recente),
  georreferenciados com incerteza <= 30 km, adequada à grade de 30'.
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analise_cuscuta_climex" / "dados"

d = pd.read_csv(ROOT / "data/processed/cuscuta_dados_geral_regularizado.csv", low_memory=False)
p = d[(d.species == "Cuscuta partita") & (d.coord_source == "original")].dropna(subset=["lat", "lon"]).copy()
p = p[~((p.lat == 0) | (p.lon == 0))]

g = pd.read_csv(ROOT / "data/external/gbif/cuscuta_partita_gbif.csv", low_memory=False)
cat = g.catalogNumber.astype(str)
uefs = set(cat[g.institutionCode == "UEFS"].str.lstrip("0"))
huefs = g[cat.str.match(r"^HUEFS0") & cat.str.replace(r"^HUEFS0*", "", regex=True).isin(uefs)]
gid = p.record_url.fillna("").str.extract(r"gbif\.org/occurrence/(\d+)")[0]
n0 = len(p)
p = p[~gid.isin(huefs.gbifID.astype(str))]
print(f"cópias HUEFS removidas: {n0 - len(p)}")

swap = (p.lat < -30) & (p.lon > -20)
p.loc[swap, ["lat", "lon"]] = p.loc[swap, ["lon", "lat"]].values

loc = p.locality.fillna("").str.strip().str.lower()
p = p[~loc.isin(["colombia", "bolivia", "venezuela", "brasil", "brazil"])]
p = p[~((p.country.fillna("").str.startswith("Venezuela")) & (p.lat < 0))]

p["pais"] = "Brasil"
fora = p.lon < -60
fora |= p.lat > 5
p.loc[fora & (p.lon < -72), "pais"] = "Colômbia"
p.loc[fora & (p.lon >= -72) & (p.lat > 12), "pais"] = "Curaçao"
p.loc[fora & (p.lon >= -72) & (p.lat <= 12), "pais"] = "Venezuela"
p.loc[(p.lat < -10) & (p.lon < -60), "pais"] = "Bolívia"
# o único ponto 'fora' ao sul é MS/Bolívia: checa pelo campo country
p.loc[p.country.fillna("").str.lower().str.startswith("brazil") | p.country.fillna("").str.lower().str.startswith("brasil"), "pais"] = "Brasil"

p = p.round({"lat": 3, "lon": 3}).drop_duplicates(["lat", "lon"])
p["conjunto"] = p.pais.map(lambda s: "calibracao" if s == "Brasil" else "validacao")
p["coord_uncertainty_km"] = 1
p["georef_method"] = "original"
p["record_ref"] = p.record_url

sup = pd.read_csv(OUT / "ocorrencias_suplementares.csv")
sup = sup[sup.coord_uncertainty_km <= 30]
p = pd.concat([p, sup], ignore_index=True).round({"lat": 3, "lon": 3}).drop_duplicates(["lat", "lon"])

cols = ["pais", "conjunto", "lat", "lon", "locality", "source", "year",
        "coord_uncertainty_km", "georef_method", "record_ref"]
p[cols].to_csv(OUT / "ocorrencias_cuscuta_partita_limpas.csv", index=False)
p[p.conjunto == "calibracao"][["lat", "lon"]].to_csv(OUT / "ocorrencias_calibracao.csv", index=False)
p[p.conjunto == "validacao"][["lat", "lon"]].to_csv(OUT / "ocorrencias_validacao.csv", index=False)
print(p.groupby(["conjunto", "pais"]).size())
