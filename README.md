# Adequabilidade climática de *Cuscuta partita* na América do Sul: CLIMEX e ensemble correlativo

Código, dados de ocorrência e resultados do estudo:

> Carneiro, G. H. F.; Silva, R. S. *Integração de modelos mecanicista e
> correlativo de distribuição de espécies para predizer a adequabilidade
> climática atual e futura da holoparasita* Cuscuta partita *na América do Sul.*
> Universidade Federal dos Vales do Jequitinhonha e Mucuri (UFVJM). Manuscrito
> em preparação.

O estudo combina um modelo mecanicista (CLIMEX, reimplementado em Python e
conferido com o CLIMEX 4.0.2) e um ensemble correlativo (MaxEnt, Random Forest,
GLM e GBM), compara os dois com métricas que consideram a área predita e
projeta ambos para 2041–2060 (CMIP6, SSP2-4.5 e SSP5-8.5, cinco GCMs).

## Estrutura

| Caminho | Conteúdo |
|---|---|
| `analise_cuscuta_climex/scripts/` | Pipeline numerado (`01` a `16`), estilo dos mapas e utilitários |
| `.claude/skills/climex-model/scripts/` | Motor CLIMEX em Python (índices de crescimento, estresses e EI) e conversão do CliMond |
| `analise_cuscuta_climex/dados/` | Ocorrências limpas (calibração e validação), registros suplementares, pontos de coleta próprios e rodadas de calibração |
| `analise_cuscuta_climex/dados/grades/` | Saídas em grade (0,5°): EI e estresses do CLIMEX, probabilidades do ensemble, atual e futuros |
| `analise_cuscuta_climex/tabelas/` | Parâmetros CLIMEX, métricas, áreas, sobreposição, avaliação comparativa, MESS e bootstrap |
| `analise_cuscuta_climex/figuras/` | Figuras do artigo (`*_en.png`: versões em inglês) |
| `data/external/gbif/`, `data/external/other_dbs/` | Registros brutos (GBIF, iDigBio, iNaturalist, speciesLink) |
| `data/processed/` | Base consolidada de *Cuscuta* (grupo-alvo do *background*) e planilhas de parâmetros |
| `data/external/ne_50m/` | Natural Earth 1:50m (contornos dos mapas) |

## Principais arquivos de dados

- `analise_cuscuta_climex/dados/ocorrencias_cuscuta_partita_limpas.csv`: 136 registros (125 de calibração no Brasil; 11 de validação na Colômbia, Venezuela, Curaçao e Bolívia), com fonte, método de georreferenciamento e incerteza (km).
- `analise_cuscuta_climex/tabelas/CLIMEX_parameter_Cuscuta_partita.xlsx`: parâmetros finais (CU_24).
- `analise_cuscuta_climex/tabelas/rodadas_calibracao.csv`: todas as rodadas de calibração.

## Dados climáticos (não incluídos)

Os dados climáticos são de terceiros e devem ser obtidos nas fontes originais:

- **CliMond** (Kriticos et al. 2012), CM30 1981–2010 V3, <https://www.climond.org>. Converter para `.npz` com `.claude/skills/climex-model/scripts/climond_export.py` e salvar em `data/external/climond/cm30_2000h_v3.npz`.
- **WorldClim 2.1** (Fick & Hijmans 2017), linha de base 10' e CMIP6 2041–2060. `analise_cuscuta_climex/scripts/15_cenarios_cmip6.py` baixa os arquivos para `data/external/worldclim_cmip6/` e gera as grades futuras pelo método delta.

## Reprodução

Ambiente Python ≥ 3.10 com `numpy`, `pandas`, `scipy`, `scikit-learn`, `elapid`,
`rasterio`, `geopandas`, `shapely` e `matplotlib`. Os scripts são executados em
ordem a partir de `analise_cuscuta_climex/scripts/`:

```bash
python 01_ocorrencias.py          # limpeza e divisão calibração/validação
python 02_calibracao.py           # rodadas CLIMEX
python 03_mapas.py                # EI atual (mundo e América do Sul)
python 06_sensibilidade.py        # sensibilidade dos parâmetros
python 10_ensemble_sdm.py         # ensemble com validação cruzada em blocos
python 11_comparacao.py           # sobreposição e concordância
python 14_avaliacao_comparativa.py  # avaliação com área equivalente e correlação
python 15_cenarios_cmip6.py       # CMIP6 (CLIMEX e ensemble)
python 16_mess_bootstrap.py       # MESS e bootstrap da validação
python 12_figuras_artigo.py && python 13_figuras_complementares.py   # figuras (--lang en)
```

## Licenças dos dados de terceiros

Os registros de ocorrência mantêm as licenças das bases de origem (GBIF,
iDigBio, iNaturalist, speciesLink); ao reutilizá-los, cite as fontes originais.

## Contato

Guilherme Henrique Fernandes Carneiro — henrique.guilherme@ufvjm.edu.br
Ricardo Siqueira da Silva (orientador) — UFVJM
