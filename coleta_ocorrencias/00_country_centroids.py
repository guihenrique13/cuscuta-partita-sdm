"""Gera tabela de centroide por país a partir do shapefile Natural Earth 1:50m.

Usado como fallback de coordenada quando só existe o nome do país (sem
localidade) -- ver script 08_regularize_coordinates.py.

Requer: geopandas, shapely, pyogrio (pip install geopandas shapely pyogrio)
Fonte do shapefile: https://naciscdn.org/naturalearth/50m/cultural/ne_50m_admin_0_countries.zip
"""
import json

import geopandas as gpd

import os

# raiz do repositório (pasta acima de coleta_ocorrencias/), independe do diretório atual
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

SHAPEFILE = ROOT + "/data/external/ne_50m/ne_50m_admin_0_countries.shp"
OUT_FILE = ROOT + "/data/external/country_centroids.json"


if __name__ == "__main__":
    world = gpd.read_file(SHAPEFILE)
    world["centroid"] = world.geometry.centroid  # aproximação plana, suficiente para fallback de mapa

    centroids = {}
    for _, row in world.iterrows():
        pt = (row["centroid"].y, row["centroid"].x)
        for key in (row["NAME"], row["SOVEREIGNT"], row["ADMIN"]):
            centroids[key] = pt

    with open(OUT_FILE, "w") as f:
        json.dump(centroids, f)

    print(len(centroids), "nomes de país/entidade mapeados")
