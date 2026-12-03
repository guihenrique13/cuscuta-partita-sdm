# coleta_ocorrencias

Pipeline de coleta e consolidação dos dados de ocorrência de *Cuscuta partita*
e das espécies congêneres presentes na árvore filogenética (rbcL), a partir de
bancos públicos (GBIF, iDigBio, iNaturalist, EPPO, GenBank) e dos pontos de
coleta própria. O produto final é uma tabela única,
`data/processed/cuscuta_dados_geral_regularizado.csv`, com uma linha por
registro, a fonte de origem e a procedência da coordenada.

## Como rodar

Todos os scripts calculam a raiz do repositório a partir do próprio arquivo:

```python
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
```

e montam todos os caminhos a partir de `ROOT` (`ROOT/data/external/...`,
`ROOT/data/processed/...`). Por isso podem ser executados de **qualquer
diretório**, por exemplo, a partir da raiz do repositório:

```bash
python coleta_ocorrencias/01_gbif_partita.py
```

Os scripts usam apenas a biblioteca padrão do Python (`urllib`, `json`, `csv`),
exceto `00_country_centroids.py`, que precisa de `geopandas`, `shapely` e
`pyogrio`.

### Pastas de saída

Os scripts que gravam em `data/external/` criam as pastas de destino se elas
não existirem (`os.makedirs`).


### Ordem de execução

| Ordem | Script | Depende de |
|---|---|---|
| 1 | `00_country_centroids.py` | shapefile Natural Earth em `data/external/ne_50m/` |
| 2 | `01_gbif_partita.py` | rede |
| 3 | `02_gbif_congeneres.py` | rede |
| 4 | `03_idigbio.py` | rede |
| 5 | `04_inaturalist.py` | rede |
| 6 | `05_eppo_status.py` | rede e `EPPO_API_KEY` |
| 7 | `06_genbank_vouchers.py` | rede |
| 8 | `07_merge_master_csv.py` | saídas de 01 a 06 |
| 9 | `08_regularize_coordinates.py` | saídas de 00 e 07, rede (Nominatim) |

Os scripts 01 a 06 são independentes entre si e podem rodar em qualquer ordem.
O 00 só é necessário antes do 08.

## Pré-requisitos

- **Shapefile Natural Earth 1:50m, Admin 0 (Countries)**, para o
  `00_country_centroids.py` (e para os mapas da análise): baixar
  `https://naciscdn.org/naturalearth/50m/cultural/ne_50m_admin_0_countries.zip`
  e extrair em `data/external/ne_50m/`, de modo que exista
  `data/external/ne_50m/ne_50m_admin_0_countries.shp`.
- **Chave do EPPO**, para o `05_eppo_status.py`: criar conta gratuita em
  https://data.eppo.int, ativar o acesso à API (escopos de taxonomia e
  categorização) e exportar a chave:
  ```bash
  export EPPO_API_KEY="sua_chave"
  ```
  Sem a variável, o script encerra com a mensagem
  `defina EPPO_API_KEY antes de rodar este script`.

Nenhuma outra fonte exige autenticação.

## Scripts

### `00_country_centroids.py`: centroides de países

- **O que faz:** lê o shapefile Natural Earth com `geopandas`, calcula o
  centroide geométrico de cada país (aproximação plana, em graus, suficiente
  para fallback de mapa) e associa o par (lat, lon) a três nomes de cada
  feição: `NAME`, `SOVEREIGNT` e `ADMIN`.
- **Entrada:** `data/external/ne_50m/ne_50m_admin_0_countries.shp`.
- **Saída:** `data/external/country_centroids.json` (dicionário
  `nome do país -> [lat, lon]`).
- **Uso:** fallback de coordenada no script 08 quando só se conhece o país.
- **Tempo:** segundos; não acessa a rede.

### `01_gbif_partita.py`: GBIF, *C. partita*

- **API:** GBIF REST. Primeiro
  `GET https://api.gbif.org/v1/species/match?name=Cuscuta%20partita` para obter
  o `usageKey` (taxonKey); depois páginas de
  `GET https://api.gbif.org/v1/occurrence/search?taxonKey=...&limit=300&offset=...`
  até `endOfRecords`, com pausa de 0,3 s entre páginas.
- **Saída:** `data/external/gbif/cuscuta_partita_gbif_raw.json` (lista de
  registros brutos do GBIF, com todos os campos).
- **Chave:** não.
- **Tempo:** poucos segundos (algumas centenas de registros).

### `02_gbif_congeneres.py`: GBIF, congêneres

- **O que faz:** mesma lógica do 01 para nove congêneres da árvore rbcL:
  *C. reflexa*, *C. europaea*, *C. gronovii*, *C. longiloba*,
  *C. werdermannii*, *C. incurvata*, *C. xanthochortos*, *C. corniculata* e
  *C. platyloba*.
- **API:** as mesmas rotas `species/match` e `occurrence/search`; pausa de
  0,2 s entre páginas e entre espécies.
- **Limite:** a paginação para quando `offset > 3000`, ou seja, no máximo cerca
  de 3.300 registros por espécie. Isso trunca as espécies muito amostradas
  (*C. europaea*, *C. gronovii*), o que é aceitável porque elas servem só como
  grupo-alvo.
- **Saída:** `data/external/gbif/congeneres/congeneres_gbif_raw.json`
  (dicionário `nome canônico -> lista de registros`).
- **Chave:** não.
- **Tempo:** cerca de 1 a 2 minutos.

### `03_idigbio.py`: iDigBio

- **API:** iDigBio Search API v2,
  `GET https://search.idigbio.org/v2/search/records/?rq={"scientificname": "Cuscuta partita"}&limit=1000`
  (uma única requisição, sem paginação; suficiente porque o total é pequeno).
- **Saídas:**
  - `data/external/other_dbs/idigbio_raw.json` (resposta completa, usada no 07);
  - `data/external/other_dbs/idigbio_cuscuta_partita.csv` com `uuid`,
    `scientificname`, `country`, `stateprovince`, `locality`, `lat`, `lon`,
    `year`, `institutioncode`, `recordedby`.
- **Chave:** não.
- **Tempo:** segundos.

### `04_inaturalist.py`: iNaturalist

- **API:** iNaturalist v1.
  `GET https://api.inaturalist.org/v1/taxa?q=Cuscuta%20partita` (primeiro
  resultado com `rank = species`) e depois
  `GET https://api.inaturalist.org/v1/observations?taxon_id=...&per_page=200`.
  Só a primeira página (até 200 observações) é baixada.
- **Saídas:**
  - `data/external/other_dbs/inaturalist_cuscuta_partita_raw.json` (usado no 07);
  - `data/external/other_dbs/inaturalist_cuscuta_partita.csv` com `id`,
    `place_guess`, `observed_on`, `lon`, `lat`, `quality_grade`, `user_login`,
    `uri`.
- **Observação:** observações do iNaturalist também chegam pelo GBIF
  (script 01, dataset "iNaturalist research-grade observations"), portanto
  podem aparecer duplicadas na tabela consolidada. A deduplicação por
  coordenada é feita depois, em `01_ocorrencias.py`.
- **Chave:** não.
- **Tempo:** segundos.

### `05_eppo_status.py`: EPPO Global Database

- **O que faz:** consulta o status regulatório (listas de quarentena e de
  pragas por país) de *C. partita* e das nove congêneres. O EPPO **não**
  fornece coordenadas de ocorrência, apenas categorização por país.
- **API:** EPPO GD API v2, base `https://api.eppo.int/gd/v2`, cabeçalho
  `X-Api-Key`:
  - `GET /tools/search?keyword=<nome>&searchMode=1` (busca exata do código EPPO);
  - `GET /taxons/taxon/<eppocode>/categorization`.
- **Saída:** `data/external/eppo/eppo_categorization_summary.csv` com
  `species`, `eppocode`, `country`, `qlist_label`, `year_add`. Espécies com
  código mas sem categorização geram uma linha com campos vazios; espécies não
  encontradas são apenas relatadas no terminal.
- **Chave:** sim, `EPPO_API_KEY`.
- **Tempo:** segundos.

### `06_genbank_vouchers.py`: vouchers do GenBank

- **O que faz:** para 25 acessos GenBank (os melhores resultados do BLAST de
  rbcL, listados no código), baixa o registro completo e extrai, por
  expressões regulares, organismo, país, `lat_lon`, voucher, isolado, coletor e
  data de coleta.
- **API:** NCBI E-utilities,
  `GET https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=<acesso>&rettype=gb&retmode=text`,
  com pausa de 0,4 s entre acessos (o uso sem chave deve ficar abaixo de cerca
  de 3 requisições por segundo).
- **Saídas:**
  - `data/external/genbank_vouchers/<acesso>.gb` (registro GenBank em texto);
  - `data/external/genbank_vouchers_summary.csv` com `accession`, `organism`,
    `country`, `lat_lon`, `specimen_voucher`, `isolate`, `collected_by`,
    `collection_date`.
- **Chave:** não.
- **Tempo:** cerca de 20 a 30 segundos.

### `07_merge_master_csv.py`: consolidação

- **O que faz:** lê as saídas de 01 a 06 e acrescenta os 5 pontos de coleta
  própria (P1 a P5, Parque Estadual do Biribiri, Diamantina/MG, altitudes de
  990 a 1200 m, definidos no próprio código), produzindo uma tabela única com
  a fonte de cada registro, um link (`record_url`) e uma citação do registro
  individual (`citation`).
- **Entradas:**
  - `data/external/gbif/cuscuta_partita_gbif_raw.json`
  - `data/external/other_dbs/idigbio_raw.json`
  - `data/external/other_dbs/inaturalist_cuscuta_partita_raw.json`
  - `data/external/gbif/congeneres/congeneres_gbif_raw.json`
  - `data/external/eppo/eppo_categorization_summary.csv`
  - `data/external/genbank_vouchers_summary.csv`
- **Saída:** `data/processed/cuscuta_dados_geral.csv`, com as colunas
  `species, source, lat, lon, country, locality, year, extra, record_url,
  citation`.
- **Regras por fonte:**
  - GBIF (partita e congêneres): `extra = basisOfRecord`; URL
    `https://www.gbif.org/occurrence/<gbifID>`; citação no formato
    "coletor | instituição catálogo | dataset via GBIF.org".
  - iDigBio: `extra = institutioncode`; URL do portal iDigBio pelo `uuid`.
  - iNaturalist: `extra = quality_grade`; `year` são os 4 primeiros
    caracteres de `observed_on`; `country` fica vazio e `locality` recebe
    `place_guess`.
  - Coleta própria: `country = Brazil`, `extra = "ponto Pn, alt Xm"`, sem URL.
  - EPPO: sem coordenada; `extra = qlist_label`, `year = year_add`, URL
    `https://gd.eppo.int/taxon/<código>`.
  - GenBank: `lat_lon` no formato "x N y W" convertido para graus decimais com
    sinal; `locality` recebe o voucher, `year` a data de coleta, `extra` o
    número de acesso; `species` é o organismo informado no GenBank (por isso
    aparecem espécies fora da lista de congêneres, como *C. chinensis* e
    *C. suaveolens*).
- **Tempo:** segundos. Imprime o total de linhas e a contagem por fonte.
- **Nota:** no estado atual do repositório a pasta
  `data/external/gbif/congeneres/` está vazia, então reexecutar o 07 exige
  rodar o 02 antes.

### `08_regularize_coordinates.py`: regularização de coordenadas

- **O que faz:** preenche coordenadas faltantes e registra a procedência em
  uma nova coluna `coord_source`. Ordem de preferência:
  1. coordenada original do banco, se `lat` e `lon` estão preenchidos
     (`original`);
  2. geocodificação do texto `"<locality>, <country>"` no Nominatim
     (OpenStreetMap), primeiro resultado (`nominatim_locality`);
  3. se a geocodificação falha, centroide do país (`centroide_pais_fallback`);
  4. se não há localidade, apenas país, centroide do país (`centroide_pais`);
  5. sem localidade nem país reconhecido: `sem_dado` (linha mantida, sem
     lat/lon).

  Os nomes "brazil" e "brasil" são normalizados para "Brazil", e
  "unknown or invalid" é tratado como país ausente.
- **API:** `GET https://nominatim.openstreetmap.org/search?q=...&format=json&limit=1`,
  com `User-Agent` próprio do projeto, tempo limite de 15 s e pausa de 1,1 s
  após cada consulta nova (política de uso justo do Nominatim: no máximo
  1 requisição por segundo). Falhas de rede são tratadas como "não
  encontrado" e também ficam no cache.
- **Cache:** `data/processed/.nominatim_cache.json` (consulta -> `[lat, lon]`
  ou `null`), carregado no início, salvo a cada 50 localidades processadas e
  ao final. Consultas já em cache não fazem requisição nem esperam, então uma
  reexecução é rápida.
- **Entradas:** `data/processed/cuscuta_dados_geral.csv` e
  `data/external/country_centroids.json` (gerado pelo 00).
- **Saída:** `data/processed/cuscuta_dados_geral_regularizado.csv`.
- **Chave:** não.
- **Tempo:** na primeira execução, cerca de 1,1 s por localidade distinta; para
  mais de 1.000 localidades, 20 a 30 minutos. Convém rodar em segundo plano.
- **Cuidado:** `centroide_pais` e `centroide_pais_fallback` são aproximações
  grosseiras, úteis só para mapas gerais. Nunca devem ser tratadas como local
  exato de ocorrência.

## Arquivo final: `data/processed/cuscuta_dados_geral_regularizado.csv`

Cabeçalho do arquivo atual:

```
species,source,lat,lon,country,locality,year,extra,record_url,citation,coord_source
```

| Coluna | Conteúdo |
|---|---|
| `species` | nome científico (da resposta do GBIF, da lista do script ou do organismo no GenBank) |
| `source` | `GBIF`, `iDigBio`, `iNaturalist`, `coleta_propria`, `EPPO` ou `GenBank` |
| `lat`, `lon` | graus decimais (WGS84); vazios quando `coord_source = sem_dado` |
| `country` | país como informado pela fonte (vazio no iNaturalist) |
| `locality` | localidade textual (no iNaturalist, `place_guess`; no GenBank, o voucher) |
| `year` | ano de coleta ou observação (no EPPO, ano de inclusão na lista; no GenBank, a data de coleta como texto) |
| `extra` | metadado específico da fonte: `basisOfRecord` (GBIF), código da instituição (iDigBio), `quality_grade` (iNaturalist), status regulatório (EPPO), número de acesso (GenBank), ponto e altitude (coleta própria) |
| `record_url` | link do registro individual na fonte |
| `citation` | citação textual do registro (coletor, instituição, catálogo, dataset) |
| `coord_source` | `original`, `nominatim_locality`, `centroide_pais_fallback`, `centroide_pais` ou `sem_dado` |

Composição do arquivo atual (8.735 linhas):

| Fonte | Linhas |
|---|---|
| GBIF | 8.534 |
| iDigBio | 150 |
| GenBank | 25 |
| iNaturalist | 16 |
| coleta_propria | 5 |
| EPPO | 5 |

| Procedência da coordenada | Linhas |
|---|---|
| `original` | 6.678 |
| `centroide_pais_fallback` | 1.003 |
| `centroide_pais` | 447 |
| `nominatim_locality` | 312 |
| `sem_dado` | 295 |

Por espécie: *C. europaea* 3.302, *C. gronovii* 3.301, *C. reflexa* 1.032,
*C. partita* 472, *C. xanthochortos* 256, *C. platyloba* 252,
*C. incurvata* 39, *C. corniculata* 37, *C. werdermannii* 18,
*C. longiloba* 6, e poucas linhas de outras espécies vindas do GenBank.

## Uso a jusante

- `analise_cuscuta_climex/scripts/01_ocorrencias.py` lê o arquivo
  regularizado, mantém só *C. partita* com `coord_source = original`, remove
  coordenadas nulas, duplicatas e registros problemáticos (cópias HUEFS,
  coordenadas invertidas, localidade igual ao nome do país) e separa os
  conjuntos de calibração (Brasil) e validação (fora do Brasil). Registros
  georreferenciados por centroide ou Nominatim não entram na calibração.
- O mesmo arquivo, com todas as espécies e todas as linhas que têm
  coordenada, serve de **background de grupo-alvo** (*target-group
  background*): as células com registros de *Cuscuta* recebem peso maior no
  sorteio de pseudoausências, para corrigir o viés de amostragem dos modelos
  correlativos (`10_ensemble_sdm.py`, `15_cenarios_cmip6.py`,
  `19_ensemble_aninhado.py`). O arquivo também é lido por
  `07_validacao_metricas.py` e citado como fonte em `04_tabelas.py`.

## Arquivos em `data/external/` não gerados por este pipeline

- `data/external/gbif/cuscuta_partita_gbif.csv`: exportação tabular do GBIF,
  lida diretamente por `01_ocorrencias.py` para identificar as cópias HUEFS.
- `data/external/other_dbs/specieslink_cuscuta_partita.csv` e `.json`:
  registros do speciesLink obtidos fora destes scripts (ver fontes
  descartadas).

## Fontes descartadas

- **speciesLink/CRIA:** a API exige chave individual por usuário
  (specieslink.net/ws/apikey), por isso não há script de coleta automática
  aqui. Registros adicionais do speciesLink entram na análise por
  `analise_cuscuta_climex/dados/ocorrencias_suplementares.csv`.
- **CABI Compendium:** sem API pública gratuita, apenas por assinatura.
