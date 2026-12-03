# Scripts da análise de *Cuscuta partita*

Esta pasta contém o pipeline completo da modelagem de distribuição de *Cuscuta partita* na América do Sul, feito para a disciplina de Modelagem de Distribuição de Espécies (UFVJM). A análise combina duas abordagens:

1. **Modelo mecanístico CLIMEX**, reimplementado em Python. O motor (equações do manual do CLIMEX v4) está em `../../motor_climex/` (`climex_engine.py`, `climate_prep.py`) e é chamado em lote pelo módulo `climex_lote.py` desta pasta.
2. **Modelo correlativo em ensemble** (MaxEnt, Random Forest, GLM e GBM), ponderado pelo TSS, com validação cruzada em blocos espaciais.

Os dois modelos são comparados no clima atual e projetados para cenários futuros.

## Como executar

Todos os scripts são executados a partir da raiz do repositório:

```bash
python analise_cuscuta_climex/scripts/NN_nome.py [opções]
```

Os caminhos são resolvidos a partir de `__file__` (`ROOT = Path(__file__).resolve().parents[2]`, isto é, a raiz do repositório; `BASE = ROOT / "analise_cuscuta_climex"`), então o diretório de trabalho não importa. As bibliotecas e versões usadas estão em `requirements.txt` na raiz (numpy, pandas, scipy, scikit-learn, elapid, joblib, rasterio, pyshp, matplotlib, openpyxl, requests). O script 20 e `motor_climex/climond_export.py` usam também o pacote `access_parser` (incluído no `requirements.txt`).

Organização das saídas dentro de `analise_cuscuta_climex/`:

| Pasta | Conteúdo |
|---|---|
| `dados/` | Ocorrências limpas, parâmetros das rodadas (`rodadas.json`), pontos de coleta, cache do GBIF das hospedeiras (`dados/hospedeiras/`) |
| `dados/grades/` | Grades de resultado em CSV (EI, GI, TI, MI e estresses por célula; probabilidades do ensemble) e caches `.npz` da sensibilidade |
| `tabelas/` | Tabelas de resultado (CSV e XLSX) |
| `figuras/` | Figuras (PNG); as versões com sufixo `_en` têm rótulos em inglês |
| `artigo/` | Tabelas LaTeX geradas para o artigo (pasta não versionada) |

### Dados climáticos necessários

Os scripts leem normais mensais do CliMond (tmin, tmax, chuva e umidade relativa) já convertidas para `.npz` em `data/external/climond/` (caminhos definidos em `climex_lote.py`):

| Constante | Arquivo | Uso |
|---|---|---|
| `NPZ10` | `cm10_1975h.npz` | CliMond 10', 1961-1990 (versão da disciplina) |
| `NPZ10_2080` | `cm10_2080_a2.npz` | CliMond 10', 2080, CSIRO-Mk3.0, SRES A2 (versão da disciplina) |
| `NPZ30` | `cm30_1975h.npz` | CliMond 30', 1961-1990 |
| `NPZ30_V3` | `cm30_2000h_v3.npz` | CliMond 30' V3, 1981-2010 (linha de base do artigo) |
| `NPZ30_ACCESS1` | `cm30_access1_rcp85_2050.npz` | CMIP5 ACCESS1-0, RCP 8.5, 2040-2059 |
| `NPZ30_CNRM` | `cm30_cnrm_rcp85_2050.npz` | CMIP5 CNRM-CM5, RCP 8.5, 2040-2059 |

Os cenários CMIP6 (`cm30_cmip6_<gcm>_<ssp>_2050.npz`) não vêm prontos: são criados pelo script 15, que baixa o WorldClim 2.1 (10') para `data/external/worldclim_cmip6/` e aplica o método delta sobre a linha de base CliMond V3. Os mapas usam os shapefiles Natural Earth 1:50m em `data/external/ne_50m/`.

### Duas fases do trabalho

- **Versão da disciplina** (scripts 03 a 05 e 07 a 09): rodada final CU_23, CliMond 10' (1961-1990) e cenário 2080 SRES A2 (CSIRO-Mk3.0), seguindo o formato de Silva et al. (2017).
- **Desenho final do artigo** (scripts 06 e 10 a 21): rodada final CU_24 (CU_23 com coeficiente de evapotranspiração 0,4), CliMond 30' V3 (1981-2010) e CMIP6 2041-2060 com 5 GCMs (ACCESS-CM2, EC-Earth3-Veg, IPSL-CM6A-LR, MIROC6, MPI-ESM1-2-HR) em SSP2-4.5 e SSP5-8.5. O script 08b e partes dos scripts 10 e 11 ainda usam os cenários CMIP5 RCP 8.5 (ACCESS1-0 e CNRM-CM5), que foram mantidos como análise intermediária.

## Ordem de execução e dependências

| Script | Depende das saídas de | Observação |
|---|---|---|
| `01_ocorrencias.py` | (dados brutos em `data/`) | |
| `02_calibracao.py` | 01 | Reescreve `dados/rodadas.json` (CU_1 a CU_24) |
| `03_mapas.py` | 01, 02 | |
| `04_tabelas.py` | 01, 02 | |
| `05_estatisticas.py` | 03 | Versão da disciplina |
| `06_sensibilidade.py` | 01, `rodadas.json` (CU_24), 08b | Usa a grade CU_24 só para verificação |
| `07_validacao_metricas.py` | 03, 04 | Versão da disciplina |
| `08_cenario_futuro.py` | 01, 03, 04, funções de 05 | Versão da disciplina |
| `08b_cenario_futuro_rcp85.py` | 01, `rodadas.json` (CU_24) | Gera as grades CU_24 atuais e RCP 8.5 |
| `09_hospedeiras_maxent.py` | 01, 03 | Versão da disciplina; acessa a API do GBIF |
| `10_ensemble_sdm.py` | 01 | |
| `11_comparacao.py` | 08b, 10 | |
| `12_figuras_artigo.py` | 10, 11, 15 | Rodar depois de 10 e 11 |
| `13_figuras_complementares.py` | 06, 08b, 10, 15 | Rodar depois de 10 e 11 |
| `14_avaliacao_comparativa.py` | 08b, 10 | |
| `15_cenarios_cmip6.py` | 08b, 10 | Baixa o WorldClim 2.1 |
| `16_mess_bootstrap.py` | 10, 14, 15 | |
| `17_sintese_rodadas.py` | 01, 02, `rodadas.json` | |
| `18_validacao_loo.py` | 08b, 10, 14 | |
| `19_ensemble_aninhado.py` | 01, 10 | |
| `20_equivalencia_climex.py` | (pasta do CLIMEX/DYMEX em `software/`) | Independente do restante |
| `21_hospedeiras_cmip6.py` | 01, 09, 10, 15 | |

Observações importantes sobre a ordem:

- **Grades CU_24 com nome do artigo.** Os scripts 06, 11 a 16, 18 e 21 leem `dados/grades/ei_america_sul_cm30v3_CU24.csv`; o script 11 lê também `ei_america_sul_access1_rcp85_CU24.csv` e `ei_america_sul_cnrm_rcp85_CU24.csv`. O script 08b grava essas três grades, além de `ei_cm30v3_current.csv`, `ei_cm30v3_ACCESS1-0.csv` e `ei_cm30v3_CNRM-CM5.csv` (mesmo conteúdo, nomes usados pelo próprio 08b). Por isso o 08b deve rodar antes desses scripts.
- **Grade mundial V3.** O script 12 lê `dados/grades/ei_mundo_cm30v3_CU24.csv` (67.420 células, mesmas colunas das demais grades). Essa grade também não é escrita por nenhum script desta pasta; pode ser obtida com a função `rodar` de `03_mapas.py` aplicada a CU_24 em `NPZ30_V3` no recorte `REGIOES["mundo"]`.
- **Sobrescrita de figuras.** Os scripts 10 e 11 gravam `fig_ensemble_algorithms.png`, `fig_comparison_current.png`, `fig_agreement_all_scenarios.png` e `fig_scatter_ei_vs_ensemble.png` no estilo antigo. Os scripts 12 e 13 regravam esses nomes (e outros) no estilo final do artigo, por isso **12 e 13 devem rodar depois de 10 e 11**.
- **Caches.** `03_mapas.rodar` reaproveita a grade em `dados/grades/` se o CSV já existir, e o script 06 reaproveita o `.npz` da sensibilidade. Para recalcular do zero é preciso apagar o arquivo de cache correspondente.

Sequência sugerida para reproduzir o desenho final do artigo (depois de 01 e 02): 08b, 06, 10, 11, 14, 15, 16, 12, 13, 17, 18, 19, 21; o 20 pode rodar a qualquer momento se a pasta do CLIMEX estiver disponível.

## Descrição dos scripts

### `01_ocorrencias.py`

**Objetivo.** Limpar as ocorrências de *C. partita* e separá-las em calibração (Brasil) e validação independente (fora do Brasil: Colômbia, Venezuela e Curaçao), no mesmo espírito de Silva et al. (2017), que reservaram a região andina só para validação.

**Método.**
- Mantém só registros de *Cuscuta partita* com `coord_source == "original"` (descarta georreferenciamento por centroide ou Nominatim) e remove lat ou lon iguais a 0.
- Remove as cópias HUEFS (catálogo `HUEFS0...`) que têm gêmeo UEFS no GBIF, porque na publicação do HUEFS a latitude está corrompida.
- Corrige lat/lon invertidos (registro iDigBio de Parnamirim-PE; regra `lat < -30` e `lon > -20`).
- Remove registros cuja localidade é só o nome do país (centroide disfarçado) e o registro da Venezuela com latitude negativa (coordenada caindo na Bolívia).
- Atribui o país por regras de longitude e latitude, confirmadas pelo campo `country` para o Brasil.
- Remove duplicatas após arredondar as coordenadas para 3 casas decimais.
- Acrescenta `dados/ocorrencias_suplementares.csv` (speciesLink e GBIF recente), mantendo só registros com incerteza de georreferenciamento de no máximo 30 km, adequada à grade de 30'.

**Entradas.** `data/processed/cuscuta_dados_geral_regularizado.csv`, `data/external/gbif/cuscuta_partita_gbif.csv`, `dados/ocorrencias_suplementares.csv`.

**Saídas.** `dados/ocorrencias_cuscuta_partita_limpas.csv` (com país, conjunto, localidade, fonte, ano, incerteza e referência do registro), `dados/ocorrencias_calibracao.csv` e `dados/ocorrencias_validacao.csv` (só lat e lon).

**Uso.** `python analise_cuscuta_climex/scripts/01_ocorrencias.py`

### `02_calibracao.py`

**Objetivo.** Registrar e avaliar a calibração manual dos parâmetros CLIMEX por tentativa e erro (manual do CLIMEX, seção 6.1). Cada rodada `CU_n` é um conjunto de parâmetros no formato da planilha modelo `Parameters_Tested.xlsx`.

**Método.**
- Ponto de partida CU_1: temperaturas cardeais de germinação de *Cuscuta* (DV0 = 15, DV1 = 25, DV2 = 33, DV3 = 38 °C) e umidade do template semiárido do CLIMEX; PDD = 600.
- CU_2 a CU_10 alteram um grupo de parâmetros por vez (limites de temperatura, umidade do solo, estresses úmido, seco, de frio e de calor, PDD).
- CU_11 a CU_18 partem de CU_7 e testam o coeficiente de evapotranspiração (0,6, 0,5 e 0,4), justificado pelo manual (seção 5.3.3) porque *Cuscuta* é áfila; o motivo documentado no código é que, com coeficiente 0,8, cerca de um terço das ocorrências da Caatinga seca ficava com MI = 0.
- CU_19 a CU_23 partem de CU_17 e reforçam o estresse úmido (limitar Amazônia) e introduzem estresse de frio por graus-dia (DTCS, DHCS) para separar o planalto de Diamantina do Sul do Brasil.
- Taxas seguem a convenção do CLIMEX (THCS, DHCS e HDS negativas); `climex_lote.clean` converte para o motor.
- Métricas por rodada: porcentagem das ocorrências de calibração com EI > 0, EI ≥ 10 e EI ≥ 20 e EI mediano (CliMond 10'); as mesmas porcentagens para a validação (só conferidas, não usadas na escolha); porcentagem das células da América do Sul (CliMond 30', recorte 82°W a 34°W, 56°S a 13°N) com EI > 0 e EI ≥ 20, como controle contra um modelo que declara tudo adequado.

**Entradas.** `dados/ocorrencias_calibracao.csv`, `dados/ocorrencias_validacao.csv`, `NPZ10`, `NPZ30`.

**Saídas.** `tabelas/rodadas_calibracao.csv` (parâmetros, métricas e motivo de cada rodada) e `dados/rodadas.json` (parâmetros de cada rodada, lido pelos demais scripts).

**Uso.**
```bash
python analise_cuscuta_climex/scripts/02_calibracao.py              # todas as rodadas
python analise_cuscuta_climex/scripts/02_calibracao.py CU_22 CU_23  # só as rodadas indicadas (atualiza o CSV)
```

**Tempo aproximado.** Cerca de 5 minutos para todas as rodadas.

**Rodada final.** CU_24 (CU_23 com `evap_coef` = 0,4) está no dicionário `RODADAS` deste script, então `dados/rodadas.json` sempre sai com as 24 rodadas usadas pelos scripts 06, 08b, 15 e 17.

### `03_mapas.py` (versão da disciplina)

**Objetivo.** Gerar os mapas de Índice Ecoclimático (EI) de uma rodada, com as classes de Silva et al. (2017): inadequado (EI = 0), marginal (0 < EI < 10), adequado (10 ≤ EI < 20) e ótimo (EI ≥ 20). O módulo também é importado por vários scripts (funções `classe`, `raster`, `contornos`, `mapa_ei`, `legenda`, `rodar` e o dicionário `REGIOES`).

**Método.**
- `rodar` executa o motor CLIMEX em todas as células de um recorte e grava a grade em CSV (EI, GIa, TI, MI, CS, HS, DS, WS); se o CSV já existir, apenas o lê.
- Figura 1: mundo em CliMond 30' (1961-1990). Figura 2: América do Sul em CliMond 10', com estados brasileiros. Figura 4: estresses anuais de frio, calor, seca e umidade (0 a 100; 100 = letal). Figura 3: região de validação (80°W a 60°W, 0° a 14°N) com os pontos rotulados por país.
- Modo `--rapido`: só a América do Sul em 30', para inspeção durante a calibração.

**Entradas.** `dados/rodadas.json`, `dados/ocorrencias_cuscuta_partita_limpas.csv`, `NPZ30`, `NPZ10`, shapefiles Natural Earth.

**Saídas.** `dados/grades/ei_mundo_cm30_<tag>.csv`, `dados/grades/ei_america_sul_cm10_<tag>.csv` (`<tag>` = valor de `--sufixo` ou nome da rodada); `figuras/fig1_ei_mundial.png`, `fig2_ei_america_do_sul.png`, `fig3_validacao.png`, `fig4_estresses_america_do_sul.png`; no modo rápido, `figuras/_inspecao_<rodada>.png`.

**Uso.**
```bash
python analise_cuscuta_climex/scripts/03_mapas.py CU_23 --sufixo final   # gera as grades *_final usadas por 05, 07, 08 e 09
python analise_cuscuta_climex/scripts/03_mapas.py CU_20 --rapido         # inspeção rápida
```

### `04_tabelas.py` (versão da disciplina)

**Objetivo.** Gerar as planilhas no formato dos modelos da disciplina para a rodada final da disciplina (`FINAL = "CU_23"`).

**Método.**
- `Parameters_Tested_Cuscuta_partita.xlsx`: copia a planilha modelo e preenche uma linha por rodada (CU_1 a CU_n de `rodadas.json`), com as colunas de resultado de `rodadas_calibracao.csv` e o coeficiente de evapotranspiração; a rodada final é destacada.
- Roda CU_23 em CliMond 10' em todas as ocorrências e grava EI, GIa, estresses e classe por ocorrência.
- `CLIMEX_parameter_Cuscuta_partita.xlsx`, com quatro abas: parâmetros finais com unidade, referência e justificativa; dados fisiológicos de germinação da literatura (congênere *C. campestris*); validação ponto a ponto com resumo de porcentagens por classe; referências em ABNT.

**Entradas.** `dados/rodadas.json`, `tabelas/rodadas_calibracao.csv`, `dados/ocorrencias_cuscuta_partita_limpas.csv`, `NPZ10` e a planilha modelo do orientador `data/processed/climex_params/Parameters_Tested.xlsx`.

**Saídas.** `tabelas/Parameters_Tested_Cuscuta_partita.xlsx`, `tabelas/CLIMEX_parameter_Cuscuta_partita.xlsx`, `tabelas/ei_por_ocorrencia.csv`.

**Uso.** `python analise_cuscuta_climex/scripts/04_tabelas.py`

### `05_estatisticas.py` (versão da disciplina)

**Objetivo.** Calcular a área por classe de EI no mundo, por continente, por país e por região do Brasil, e o fator limitante nas células inadequadas.

**Método.**
- Área de cada célula = (111,32 × passo)² × cos(latitude) km².
- Atribuição de continente, país (`NAME_PT`) e UF por ponto em polígono nos shapefiles Natural Earth; UFs agrupadas nas cinco regiões do Brasil.
- Fator limitante nas células com EI = 0 da América do Sul: o estresse (CS, HS, DS ou WS) que atinge 100 ou, se nenhum atinge, "GI = 0".
- O script executa tudo ao ser importado (não tem `main`); por isso 06 e 08 copiam ou extraem só as funções.

**Entradas.** `dados/grades/ei_mundo_cm30_final.csv` e `dados/grades/ei_america_sul_cm10_final.csv` (do script 03 com `--sufixo final`), shapefiles Natural Earth.

**Saídas.** `tabelas/area_classes_continentes.csv`, `tabelas/area_classes_paises_top15.csv`, `tabelas/area_classes_brasil_regioes.csv`; percentuais do mundo, do Brasil e do fator limitante impressos no terminal.

**Uso.** `python analise_cuscuta_climex/scripts/05_estatisticas.py`

### `06_sensibilidade.py`

**Objetivo.** Análise de sensibilidade dos parâmetros CLIMEX da rodada final CU_24, um parâmetro por vez (protocolo de Taylor e Kumar, 2012), com os demais fixos.

**Método.**
- Temperaturas (DV0, DV1, DV2, DV3, TTCS, DTCS, TTHS): ±1 e ±2 °C.
- Umidade (SM0, SM1, SM2, SM3, SMDS, SMWS): −0,02, −0,01, +0,01 e +0,02 em valor absoluto (com piso em zero).
- Taxas de estresse (THCS, DHCS, THHS, HDS, HWS), PDD e coeficiente de evapotranspiração: ±10 % (taxas negativas alteradas na magnitude). No total, 66 alterações.
- Domínio: América do Sul em CliMond 30' V3 (1981-2010). Por padrão usa amostra sistemática de 1 a cada 4 células, e cada célula amostrada representa 4 células no cálculo de área; `--completo` usa todas as células.
- Métricas por alteração: área com EI > 0 e com EI ≥ 20 (milhões de km²) e variação relativa à rodada final; R² célula a célula entre EI base e alterado; número de ocorrências em cada classe de EI; ocorrências que passam a EI = 0 (com coordenadas).
- Verificação: o EI base da amostra é comparado à grade final `ei_america_sul_cm30v3_CU24.csv` e a diferença máxima é impressa.
- Figuras de rascunho: tornado com o passo extremo de cada parâmetro e mapas de ΔEI dos três parâmetros mais sensíveis (amostra preenchida na grade completa pelo vizinho mais próximo).

**Entradas.** `dados/rodadas.json` (CU_24), `dados/ocorrencias_cuscuta_partita_limpas.csv`, `NPZ30_V3`, `dados/grades/ei_america_sul_cm30v3_CU24.csv`.

**Saídas.** `tabelas/sensibilidade_parametros.csv`; cache `dados/grades/sensibilidade_ei_cm30v3_amostra.npz` (ou `_completo.npz`), reaproveitado se existir; `figuras/fig5_sensibilidade_rascunho.png` e `fig6_sensibilidade_mapas_rascunho.png`. As versões finais das figuras são feitas pelo script 13.

**Uso.**
```bash
python analise_cuscuta_climex/scripts/06_sensibilidade.py              # amostra de 1 a cada 4 células
python analise_cuscuta_climex/scripts/06_sensibilidade.py --completo   # todas as células
```

**Tempo aproximado.** Cerca de 9 minutos em 4 núcleos (modo amostra, sem cache).

**No artigo.** Tabela de sensibilidade (`tab:sensitivity`, a partir de `sensibilidade_parametros.csv`); dados das Figuras `fig5_sensibilidade` e `fig6_sensibilidade_mapas` (desenhadas pelo script 13).

### `07_validacao_metricas.py` (versão da disciplina)

**Objetivo.** Avaliar o modelo CU_23 além da taxa de acerto e rodar o modelo nos pontos de coleta próprios do Parque Estadual do Biribiri (Diamantina-MG), como validação local da borda fria.

**Método.**
- Sensibilidade (EI > 0) com IC 95 % de Wilson, sobre registros brutos e sobre ocorrências filtradas para 1 por célula de 10'.
- AUC e TSS com dois fundos: 10.000 células aleatórias ponderadas por cos(latitude) e fundo alvo-grupo (células com registros de outras espécies de *Cuscuta*, excluídas as células com *C. partita*). TSS no limiar EI > 0, TSS máximo e especificidade nos limiares 0, 5, 10 e 20.
- Índice de Boyce contínuo (Hirzel et al., 2006): janela móvel de 10 % da amplitude de EI, 101 janelas, Spearman entre o centro da janela e a razão P/E ponderada por área.
- Curva sensibilidade × prevalência para limiares de EI de 0 a 40 (base do CxIC; Early et al., 2022).
- Semente `numpy.random.default_rng(2026)`.

**Entradas.** `dados/grades/ei_america_sul_cm10_final.csv`, `tabelas/ei_por_ocorrencia.csv`, `data/processed/cuscuta_dados_geral_regularizado.csv`, `dados/pontos_coleta_PEBI.csv`, `dados/rodadas.json`, `NPZ10`.

**Saídas.** `tabelas/metricas_validacao.csv`, `tabelas/ei_pontos_PEBI.csv`, `figuras/fig7_boyce_limiares.png` (Boyce, sensibilidade × prevalência e curvas ROC).

**Uso.** `python analise_cuscuta_climex/scripts/07_validacao_metricas.py`

### `08_cenario_futuro.py` (versão da disciplina)

**Objetivo.** Projetar a rodada final da disciplina para o clima de 2080 (CliMond 10', CSIRO-Mk3.0, SRES A2) e comparar com o clima atual (1961-1990) na América do Sul. É um único GCM e cenário SRES, como em Silva et al. (2017), não um ensemble CMIP6.

**Método.**
- Roda o motor na grade de 2080 e une à grade atual por lat/lon (o script interrompe se houver célula sem par).
- Área por classe na América do Sul, no Brasil, por região do Brasil e nos 12 maiores países, com variação absoluta e relativa; matriz de transição de classes em área.
- Fator limitante nas células com EI = 0: estresse que atinge 100 ou, se nenhum, GI = 0 separado em MI = 0 (solo nunca passa de SM0) e TI = 0 (temperatura fora de DV0 a DV3).
- EI atual e futuro em cada ocorrência, com verificação contra `ei_por_ocorrencia.csv`.
- Importa `03_mapas.py` e só as funções de `05_estatisticas.py` (via `ast`, sem executar o corpo daquele script).

**Entradas.** `dados/rodadas.json`, `dados/grades/ei_america_sul_cm10_final.csv`, `tabelas/ei_por_ocorrencia.csv`, `dados/ocorrencias_cuscuta_partita_limpas.csv`, `NPZ10`, `NPZ10_2080`, shapefiles Natural Earth.

**Saídas.** `dados/grades/ei_america_sul_cm10_2080_final.csv`, `tabelas/area_classes_2080.csv`, `tabelas/ei_ocorrencias_2080.csv`, `figuras/fig8_ei_2080.png`, `figuras/fig9_mudanca_classes_2080.png`.

**Uso.** `python analise_cuscuta_climex/scripts/08_cenario_futuro.py [--rodada CU_23]`

**Tempo aproximado.** Cerca de 75 segundos.

### `08b_cenario_futuro_rcp85.py`

**Objetivo.** Rodar a rodada final CU_24 na linha de base CliMond 30' V3 (1981-2010) e em dois GCMs CMIP5 sob RCP 8.5 para 2040-2059 (ACCESS1-0 e CNRM-CM5), nas bases CliMond atualizadas fornecidas pelo orientador.

**Método.**
- Grade da América do Sul (82°W a 34°W, 56°S a 13°N) com passo de 0,5°, para os três cenários.
- Área por classe de EI em cada cenário (km² ponderado por cos(latitude)).
- Concordância entre os GCMs: células adequadas nos dois, só em um ou em nenhum.
- EI e demais índices em todas as ocorrências para cada cenário.

**Entradas.** `dados/rodadas.json` (CU_24 por padrão), `dados/ocorrencias_cuscuta_partita_limpas.csv`, `NPZ30_V3`, `NPZ30_ACCESS1`, `NPZ30_CNRM`.

**Saídas.** `dados/grades/ei_cm30v3_current.csv`, `ei_cm30v3_ACCESS1-0.csv`, `ei_cm30v3_CNRM-CM5.csv` (copiados depois como `ei_america_sul_cm30v3_CU24.csv`, `ei_america_sul_access1_rcp85_CU24.csv` e `ei_america_sul_cnrm_rcp85_CU24.csv`, ver seção de dependências); `tabelas/area_classes_rcp85.csv`, `tabelas/ei_ocorrencias_rcp85.csv`; `figuras/fig_climex_future_rcp85.png`, `figuras/fig_climex_agreement.png`.

**Uso.** `python analise_cuscuta_climex/scripts/08b_cenario_futuro_rcp85.py [--rodada CU_24]`

**No artigo.** A grade atual é a base de todas as figuras do CLIMEX no clima atual (Figuras 2 e 3 do artigo, via script 12).

### `09_hospedeiras_maxent.py` (versão da disciplina)

**Objetivo.** Modelar a guilda de hospedeiras documentadas de *C. partita* com MaxEnt e cruzar a adequabilidade climática do CLIMEX com a presença potencial de hospedeiras.

**Método.**
- Hospedeiras: *Zornia diphylla* (Caatinga; Cruz Neto et al., 2017) e sete espécies do campo rupestre de Diamantina-MG (*Calliandra fasciculata*, *Microlicia martiana*, *Miconia fallax*, *Macairea radula*, *Piptolepis pilosa*, *Lycopodiella alopecuroides*, *Melinis minutiflora*).
- Registros baixados da API do GBIF na América do Sul (até 20.000 por espécie) e limpos: remove 0/0, coordenadas inteiras (prováveis centroides), espécimes fósseis ou vivos e incerteza acima de 10 km; 1 registro por célula de 10' (distância máxima de 0,25°).
- Variáveis BIO1 a BIO19 calculadas das normais mensais do CliMond (1961-1990 e 2080 A2); seleção gulosa de até 6 variáveis com |r| < 0,7, em ordem de prioridade fixa (`ORDEM_BIO`).
- MaxEnt (elapid; atributos linear, quadrático e hinge; saída cloglog) para *C. partita* e cada hospedeira com pelo menos 15 células. Multiplicador de regularização (1 a 4) escolhido pela AUC média em validação cruzada com blocos espaciais de 5° distribuídos em 4 grupos; em empate (AUC arredondada a 2 casas) prefere o mais regularizado.
- Background alvo-grupo: 10.000 células sorteadas com peso proporcional à densidade suavizada (filtro gaussiano, sigma = 2 células de 1°) de todos os registros, com piso de 2 %.
- Limiar de presença: 10º percentil da adequabilidade nas presenças de treino.
- Sobreposição de nicho *C. partita* × hospedeira (D de Schoener e I de Warren; Warren et al., 2008), atual e 2080, e também EI do CLIMEX × hospedeira.
- Riqueza de hospedeiras previstas e área com EI ≥ 10 e pelo menos uma hospedeira adequada.
- Semente 42.

**Entradas.** `dados/ocorrencias_cuscuta_partita_limpas.csv`, `dados/grades/ei_america_sul_cm10_final.csv`, `dados/grades/ei_america_sul_cm10_2080_final.csv` (calculada com CU_23 se não existir), `dados/rodadas.json`, `NPZ10`, `NPZ10_2080`, API do GBIF (ou o cache em `dados/hospedeiras/`).

**Saídas.** Cache `dados/hospedeiras/<Especie>.csv` e `.json`; `tabelas/hospedeiras_registros.csv`, `maxent_desempenho.csv`, `sobreposicao_nicho.csv`, `area_ei_com_hospedeira.csv`, `maxent_variaveis.txt`; `figuras/fig10_climex_vs_maxent.png`, `fig11_riqueza_hospedeiras.png`, `fig12_ei_com_hospedeira.png`.

**Uso.**
```bash
python analise_cuscuta_climex/scripts/09_hospedeiras_maxent.py            # usa o cache do GBIF se existir
python analise_cuscuta_climex/scripts/09_hospedeiras_maxent.py --baixar   # força novo download
```

**Tempo aproximado.** Cerca de 13 minutos.

### `10_ensemble_sdm.py`

**Objetivo.** Ajustar o ensemble correlativo (MaxEnt, Random Forest, GLM e GBM) para *C. partita*, avaliá-lo por validação cruzada em blocos espaciais e projetá-lo para o clima atual e para os dois GCMs CMIP5 RCP 8.5 (2040-2059).

**Método.**
- Preditoras: BIO1 a BIO19 calculadas das normais mensais do CliMond 30' V3 (mesma função do script 09); seleção gulosa de até 8 variáveis com |r| < 0,7 na ordem `ORDEM_BIO`.
- Presenças: células de calibração (Brasil) a no máximo 0,35° do centro da célula, uma por célula.
- Pseudo-ausências: até 10.000 células (`--n-bg`), sorteadas com peso cos(latitude) acrescido de 0,5 nas células com registros de qualquer espécie de *Cuscuta* (correção de viés por grupo-alvo); células de presença excluídas.
- Validação cruzada: blocos espaciais de 5° atribuídos aleatoriamente (semente 42) a 4 partições.
- Algoritmos: MaxEnt (elapid; linear, quadrático e hinge; multiplicador 2; cloglog), Random Forest (500 árvores), GLM (regressão logística, `max_iter` = 1000) e GBM (200 árvores, profundidade 5). RF, GLM e GBM usam variáveis padronizadas.
- Por partição: AUC e TSS no limiar de máximo TSS (procurado em todos os valores preditos via curva ROC), sensibilidade e especificidade.
- Limiar final de cada algoritmo: máximo TSS nas predições fora da amostra combinadas das 4 partições (e não nos dados de treino, que são otimistas para o RF).
- Ensemble: média ponderada pelo TSS médio de validação cruzada, incluindo só algoritmos com TSS > 0,4 (pesos iguais se nenhum passar). O ensemble é avaliado nas mesmas predições fora da amostra, partição por partição, e seu limiar é o de máximo TSS nessas predições.
- Importância das variáveis por permutação na partição de teste (queda de AUC).
- Área adequada (probabilidade ≥ limiar) por cenário, para o ensemble e cada algoritmo.

**Entradas.** `dados/ocorrencias_calibracao.csv`, `dados/ocorrencias_validacao.csv`, `dados/ocorrencias_cuscuta_partita_limpas.csv`, `data/processed/cuscuta_dados_geral_regularizado.csv`, `NPZ30_V3`, `NPZ30_ACCESS1`, `NPZ30_CNRM`.

**Saídas.** `tabelas/ensemble_metricas.csv` (AUC, TSS, sensibilidade, especificidade e limiar por algoritmo e do ensemble), `tabelas/ensemble_variaveis.csv`, `tabelas/ensemble_area_classes.csv`; `dados/grades/ensemble_cm30v3.csv`, `ensemble_access1_rcp85.csv`, `ensemble_cnrm_rcp85.csv`; `figuras/fig_ensemble_current.png`, `fig_ensemble_algorithms.png` (sobrescrita pelo 12), `fig_ensemble_importance.png`, `fig_ensemble_future.png`.

**Uso.**
```bash
python analise_cuscuta_climex/scripts/10_ensemble_sdm.py               # padrão: 10.000 pseudo-ausências
python analise_cuscuta_climex/scripts/10_ensemble_sdm.py --n-bg 5000   # menos pseudo-ausências (mais rápido)
```

**No artigo.** Tabela de métricas do ensemble (`tab:metrics`); `ensemble_metricas.csv` fornece o limiar usado por 11 a 21; a grade `ensemble_cm30v3.csv` é a base das Figuras do ensemble.

### `11_comparacao.py`

**Objetivo.** Comparar o CLIMEX (CU_24) e o ensemble no clima atual e nos cenários CMIP5 RCP 8.5.

**Método.**
- União das grades por lat/lon arredondadas a 3 casas.
- Sobreposição de nicho entre o EI normalizado pelo máximo e a probabilidade do ensemble (D de Schoener e I de Warren).
- Concordância binária (EI > 0 × probabilidade ≥ limiar do ensemble): área em que ambos são adequados, só CLIMEX, só ensemble e nenhum, e porcentagem de células concordantes.
- Acertos de cada modelo nas ocorrências de calibração e validação (impressos).
- Correlação de Spearman entre EI e probabilidade nas ocorrências de calibração.

**Entradas.** `dados/grades/ei_america_sul_cm30v3_CU24.csv`, `ei_america_sul_access1_rcp85_CU24.csv`, `ei_america_sul_cnrm_rcp85_CU24.csv`, `ensemble_cm30v3.csv`, `ensemble_access1_rcp85.csv`, `ensemble_cnrm_rcp85.csv`, `tabelas/ensemble_metricas.csv`, `dados/ocorrencias_cuscuta_partita_limpas.csv`.

**Saídas.** `tabelas/overlap_climex_ensemble.csv`, `tabelas/agreement_climex_ensemble.csv`; `figuras/fig_comparison_current.png`, `fig_agreement_current.png`, `fig_scatter_ei_vs_ensemble.png`, `fig_agreement_all_scenarios.png` (três delas sobrescritas pelo script 12).

**Uso.** `python analise_cuscuta_climex/scripts/11_comparacao.py`

**No artigo.** Linha do clima atual das Tabelas de sobreposição (`tab:overlap`) e concordância (`tab:concordance`).

### `12_figuras_artigo.py`

**Objetivo.** Produzir as figuras principais do artigo no estilo final (`estilo_mapas.py`) a partir das grades já calculadas: CLIMEX CU_24 (linha de base V3 e consenso CMIP6 de 5 GCMs) e ensemble.

**Método.**
- Figura 1 (`fig1_ei_global`): EI mundial em 30' V3.
- Figura 2 (`fig2_ei_sa_scenarios`): EI na América do Sul no clima atual e na mediana dos 5 GCMs para SSP2-4.5 e SSP5-8.5, com barra de proporção de área por classe abaixo de cada mapa.
- Figura 3 (`fig3_stresses_sa`): estresses anuais CS, HS, DS e WS no clima atual.
- Figura 4 (`fig4_gcm_agreement`): mudança no CLIMEX por regra de maioria entre os 5 GCMs: adequado no atual e no futuro (≥ 3 GCMs), perda (EI > 0 no atual e em menos de 3 GCMs), ganho com ≥ 3 GCMs, ganho com 1 ou 2 GCMs e inadequado em todos; porcentagem de área de cada categoria na legenda.
- `fig_ensemble_algorithms`: probabilidade de cada algoritmo e do ensemble ponderado.
- `fig_comparison_current`: EI × probabilidade do ensemble com a isolinha do limiar de TSS.
- `fig_agreement_all_scenarios`: concordância CLIMEX × ensemble nos três cenários, com porcentagem de concordância ponderada por área.
- `fig_scatter_ei_vs_ensemble`: EI × probabilidade nas ocorrências, com ρ de Spearman nas ocorrências de calibração.
- Rótulos em português (vírgula decimal) ou inglês (`--lang en`, arquivos com sufixo `_en`).

**Entradas.** `dados/grades/ei_mundo_cm30v3_CU24.csv`, `ei_america_sul_cm30v3_CU24.csv`, `ei_america_sul_cmip6_ssp245_consenso_CU24.csv`, `ei_america_sul_cmip6_ssp585_consenso_CU24.csv`, `ensemble_cm30v3.csv`, `ensemble_cmip6_ssp245_consenso.csv`, `ensemble_cmip6_ssp585_consenso.csv`, `tabelas/ensemble_metricas.csv`, `dados/ocorrencias_cuscuta_partita_limpas.csv`.

**Saídas.** Em `figuras/`: `fig1_ei_global`, `fig2_ei_sa_scenarios`, `fig3_stresses_sa`, `fig4_gcm_agreement`, `fig_ensemble_algorithms`, `fig_comparison_current`, `fig_agreement_all_scenarios`, `fig_scatter_ei_vs_ensemble` (`.png` ou `_en.png`).

**Uso.**
```bash
python analise_cuscuta_climex/scripts/12_figuras_artigo.py            # rótulos em português
python analise_cuscuta_climex/scripts/12_figuras_artigo.py --lang en  # rótulos em inglês
```

**Ordem.** Rodar depois de 10 e 11, que gravam alguns desses nomes no estilo antigo, e depois de 15.

**No artigo.** Figuras `fig:global`, `fig:climex_sa`, `fig:stresses`, `fig:gcm_agree`, `fig:ensemble_algos`, `fig:comparison`, `fig:agreement` e `fig:scatter`.

### `13_figuras_complementares.py`

**Objetivo.** Produzir as figuras complementares do artigo no estilo final: sensibilidade, validação regional, importância das variáveis e projeções futuras do ensemble.

**Método.**
- `fig5_sensibilidade`: tornado dos 12 parâmetros de maior variação (passo extremo de redução e de aumento), para a área com EI > 0 e a área ótima (EI ≥ 20), a partir de `sensibilidade_parametros.csv`.
- `fig6_sensibilidade_mapas`: mapas de EI perturbado menos EI final para os passos extremos de DV2, DV0 e HWS (escala de −20 a +20), a partir do cache `.npz` do script 06.
- `fig_validacao_regiao`: região de validação (80°W a 60°W, 0° a 14°N) com os registros independentes marcados como preditos ou não por cada modelo (CLIMEX: EI > 0; ensemble: probabilidade ≥ limiar).
- `fig_ensemble_importancia`: importância por permutação (ΔAUC) de cada variável por algoritmo e média dos quatro.
- `fig_ensemble_futuro`: probabilidade do ensemble no clima atual e no consenso (média dos 5 GCMs) de cada SSP, com a isolinha do limiar e a porcentagem de área acima dele.
- Opção `--lang en` como no script 12.

**Entradas.** `tabelas/sensibilidade_parametros.csv`, `dados/grades/sensibilidade_ei_cm30v3_amostra.npz`, `NPZ30_V3`, `dados/grades/ei_america_sul_cm30v3_CU24.csv`, `ensemble_cm30v3.csv`, `ensemble_cmip6_ssp245_consenso.csv`, `ensemble_cmip6_ssp585_consenso.csv`, `tabelas/ensemble_metricas.csv`, `tabelas/ensemble_variaveis.csv`, `dados/ocorrencias_cuscuta_partita_limpas.csv`.

**Saídas.** Em `figuras/`: `fig5_sensibilidade`, `fig6_sensibilidade_mapas`, `fig_validacao_regiao`, `fig_ensemble_importancia`, `fig_ensemble_futuro` (`.png` ou `_en.png`).

**Uso.** `python analise_cuscuta_climex/scripts/13_figuras_complementares.py [--lang en]`

**No artigo.** Figuras `fig:tornado`, `fig:sens_maps`, `fig:validation`, `fig:importance` e `fig:ensemble_future`.

### `14_avaliacao_comparativa.py`

**Objetivo.** Comparar CLIMEX e ensemble em condições equivalentes, sem premiar a sobreprevisão. A sensibilidade no limiar próprio de cada modelo favorece o modelo que prevê mais área (o docstring registra que o CLIMEX com EI > 0 cobre cerca de 60 % da América do Sul e o ensemble cerca de 15 %).

**Método.**
- Curvas de omissão: os dois escores são ordenados sobre a área de estudo e cortados nas mesmas frações de área; empates são tratados de forma conservadora (o bloco empatado entra ou sai inteiro). Sensibilidade nas frações 5, 10, 20, 30, 40 e 60 % e área sob a curva (AUC_área; 0,5 para um modelo aleatório).
- Índice de Boyce contínuo calculado sobre postos (independente de escala, para comparar EI e probabilidade), 101 janelas de largura 0,1, ponderado por área.
- TSS com 5.000 pseudo-ausências sorteadas com peso de área fora das células de presença (semente 42), no limiar operacional de cada modelo (CLIMEX: EI > 0; ensemble: limiar de máximo TSS) e no melhor limiar (Yoon e Lee, 2023).
- Correlação de Spearman EI × probabilidade na área de estudo inteira, só nas células com EI > 0 e nas ocorrências de calibração.
- Avaliação separada para as células de calibração e as de validação independente.

**Entradas.** `dados/grades/ei_america_sul_cm30v3_CU24.csv`, `dados/grades/ensemble_cm30v3.csv`, `tabelas/ensemble_metricas.csv`, `dados/ocorrencias_cuscuta_partita_limpas.csv`.

**Saídas.** `tabelas/avaliacao_comparativa.csv`, `tabelas/correlacao_climex_ensemble.csv`, `figuras/fig_curvas_omissao.png` (ou `_en.png`).

**Uso.** `python analise_cuscuta_climex/scripts/14_avaliacao_comparativa.py [--lang en]`

**No artigo.** Tabela `tab:fair` e Figura `fig:omission`. As funções `area_curve`, `auc_area`, `boyce`, `tss_at` e `best_tss` são reutilizadas pelos scripts 16 e 18.

### `15_cenarios_cmip6.py`

**Objetivo.** Gerar os cenários CMIP6 para 2041-2060 (SSP2-4.5 e SSP5-8.5, 5 GCMs) e projetar neles o CLIMEX CU_24 e o ensemble.

**Método.**
- Baixa do WorldClim 2.1 (10') as normais mensais de tmin, tmax e precipitação da linha de base (1970-2000) e dos 5 GCMs × 2 SSPs.
- Agrega de 10' para 30' por média dos blocos 3 × 3 (ignorando NaN) e calcula anomalias: diferença para temperaturas e razão para precipitação (razão limitada a 0 a 5 quando a precipitação base é ≥ 1 mm; caso contrário, aplica a diferença absoluta, com piso zero).
- Aplica as anomalias à linha de base CliMond CM30 V3 (1981-2010) pelo método delta; células sem dado no WorldClim (ilhas, costa) recebem a anomalia do vizinho válido mais próximo; se tmax < tmin após o delta, ambas recebem a média. A umidade relativa é mantida na linha de base do CliMond, porque o WorldClim não a fornece.
- Roda CU_24 em cada cenário e monta o consenso por SSP: mediana do EI dos 5 GCMs e número de GCMs com EI > 0.
- Reajusta o ensemble final exatamente como o script 10 (mesmos dados, semente, sorteio de background e configurações), com pesos e limiar lidos de `ensemble_metricas.csv`, e verifica a reprodução comparando com `ensemble_cm30v3.csv` (diferença máxima impressa). Projeta para cada GCM e monta o consenso por SSP: média das probabilidades e número de GCMs acima do limiar.
- Área por classe de EI, área do ensemble acima do limiar, sobreposição (D, I) e concordância CLIMEX × ensemble no consenso.

**Entradas.** `NPZ30_V3`, `dados/rodadas.json` (CU_24), `dados/grades/ei_america_sul_cm30v3_CU24.csv`, `dados/grades/ensemble_cm30v3.csv`, `tabelas/ensemble_metricas.csv`, `dados/ocorrencias_calibracao.csv`, `dados/ocorrencias_cuscuta_partita_limpas.csv`, `data/processed/cuscuta_dados_geral_regularizado.csv`; downloads do WorldClim (`geodata.ucdavis.edu`).

**Saídas.**
- `data/external/worldclim_cmip6/` (arquivos brutos) e `data/external/climond/cm30_cmip6_<gcm>_<ssp>_2050.npz` (reaproveitados se existirem).
- `dados/grades/ei_america_sul_cmip6_<gcm>_<ssp>_CU24.csv`, `ei_america_sul_cmip6_<ssp>_consenso_CU24.csv`, `ensemble_cmip6_<gcm>_<ssp>.csv`, `ensemble_cmip6_<ssp>_consenso.csv`.
- `tabelas/area_classes_cmip6.csv`, `ensemble_area_cmip6.csv`, `overlap_agreement_cmip6.csv`, `ei_ocorrencias_cmip6.csv`.

**Uso.** `python analise_cuscuta_climex/scripts/15_cenarios_cmip6.py`

**No artigo.** Tabela de áreas por classe (`tab:areas`), colunas CMIP6 das Tabelas `tab:overlap` e `tab:concordance`; grades usadas pelas Figuras 2 e 4, `fig_ensemble_futuro` e pelos scripts 16 e 21.

### `16_mess_bootstrap.py`

**Objetivo.** Quantificar a extrapolação climática nos cenários CMIP6 (MESS) e a incerteza da comparação CLIMEX × ensemble na validação independente (bootstrap).

**Método.**
- MESS (Elith et al., 2010) de cada GCM × SSP em relação ao clima atual da área de estudo (domínio do background do ensemble), nas mesmas variáveis bioclimáticas do ensemble. Reporta a porcentagem da área com MESS < 0, a variável mais dissimilar e quanto da área futura adequada do ensemble está em clima sem análogo; agrega também a área com MESS < 0 em pelo menos 3 dos 5 GCMs e conta as ocorrências nessa situação.
- Bootstrap com 2.000 reamostragens (com reposição) das células de validação independente, recalculando AUC_área, índice de Boyce e TSS máximo dos dois modelos e a diferença ensemble − CLIMEX (IC 95 % por percentis e proporção de reamostragens com diferença > 0). Usa as mesmas funções e o mesmo sorteio de pseudo-ausências do script 14.

**Entradas.** `NPZ30_V3`, `data/external/climond/cm30_cmip6_<gcm>_<ssp>_2050.npz`, `dados/grades/ensemble_cmip6_<gcm>_<ssp>.csv`, `dados/grades/ei_america_sul_cm30v3_CU24.csv`, `dados/grades/ensemble_cm30v3.csv`, `tabelas/ensemble_metricas.csv`, `dados/ocorrencias_cuscuta_partita_limpas.csv`.

**Saídas.** `tabelas/mess_cmip6.csv`, `tabelas/bootstrap_validacao.csv`, `figuras/fig_mess_cmip6.png` (ou `_en.png`).

**Uso.**
```bash
python analise_cuscuta_climex/scripts/16_mess_bootstrap.py               # MESS e bootstrap
python analise_cuscuta_climex/scripts/16_mess_bootstrap.py --lang en     # rótulos em inglês
python analise_cuscuta_climex/scripts/16_mess_bootstrap.py --skip-boot   # só o MESS
```

**No artigo.** Figura `fig:mess` e Tabela `tab:boot`.

### `17_sintese_rodadas.py`

**Objetivo.** Sintetizar todas as rodadas de calibração (CU_1 a CU_24) recalculadas com os dados atuais, mostrando o que mudou em cada rodada, quantas ocorrências passaram a EI > 0 e quanto a área predita cresceu (resposta ao revisor).

**Método.**
- Clima CliMond 30' V3 (1981-2010), grade completa no recorte da América do Sul (sem subamostragem). Ocorrências atribuídas à célula mais próxima dentro do recorte; área ponderada por cos(latitude).
- Para contexto, conta também as ocorrências de calibração com EI > 0 na linha de base antiga (CM30 1961-1990), em que CU_1 a CU_23 foram escolhidas.
- Cada rodada é comparada com sua rodada-base ("pai"): a rodada anterior com menos parâmetros diferentes (em empate, a mais recente), pois as rodadas não formam uma cadeia linear.
- Métricas: ocorrências de calibração e validação com EI > 0, EI mediano, área com EI > 0 e EI ≥ 20, ocorrências recuperadas e perdidas, variação de área e custo marginal (Δárea / Δocorrências, só quando Δn > 0). Marca a linhagem que leva a CU_24.
- Os motivos de cada rodada são importados de `02_calibracao.py` (o motivo de CU_24 está no próprio script).

**Entradas.** `dados/rodadas.json`, `dados/ocorrencias_cuscuta_partita_limpas.csv`, `NPZ30_V3`, `NPZ30`, `02_calibracao.py` (importado).

**Saídas.** `tabelas/sintese_rodadas.csv`, `artigo/tab_sintese_rodadas.tex` (linhagem do modelo final) e `artigo/tab_sintese_rodadas_sup.tex` (todas as rodadas por fase).

**Uso.**
```bash
python analise_cuscuta_climex/scripts/17_sintese_rodadas.py            # recalcula tudo
python analise_cuscuta_climex/scripts/17_sintese_rodadas.py --so-tex   # só regenera os .tex a partir do CSV
```

**No artigo.** Tabela `tab:sintese_rodadas` (texto principal) e `tab:sintese_rodadas_sup` (apêndice).

### `18_validacao_loo.py`

**Objetivo.** Avaliar a estabilidade da comparação na validação independente por *leave-one-cell-out* (jackknife): os 11 registros independentes caem em 10 células de 0,5°, e cada célula é removida uma vez.

**Método.**
- Para cada célula removida, as 9 restantes são avaliadas com as mesmas funções dos scripts 14 e 16: AUC_área, Boyce contínuo sobre postos, sensibilidade no limiar próprio de cada modelo e TSS máximo contra as mesmas 5.000 pseudo-ausências ponderadas por área.
- Registra a diferença ensemble − CLIMEX e resume mínimo, máximo, número de remoções com diferença ≤ 0, inversões de sinal e a célula mais influente.
- O próprio script adverte que, com 9 células, o índice de Boyce é instável.

**Entradas.** `dados/grades/ei_america_sul_cm30v3_CU24.csv`, `dados/grades/ensemble_cm30v3.csv`, `tabelas/ensemble_metricas.csv`, `dados/ocorrencias_cuscuta_partita_limpas.csv`.

**Saídas.** `tabelas/validacao_loo.csv`, `artigo/tab_validacao_loo.tex`.

**Uso.** `python analise_cuscuta_climex/scripts/18_validacao_loo.py`

**Tempo aproximado.** Cerca de 1 minuto; reproduz os resultados exatamente.

**No artigo.** Tabela `tab:validacao_loo`.

### `19_ensemble_aninhado.py`

**Objetivo.** Avaliar o ensemble com validação cruzada aninhada em blocos espaciais (resposta ao revisor). No script 10, limiares e pesos são escolhidos sobre as mesmas predições fora da amostra usadas para reportar o desempenho; aqui essa escolha é feita só nos dados de treino.

**Método.**
- Preparação dos dados (variáveis, presenças, background por grupo-alvo, blocos e sementes) idêntica ao script 10, importando suas funções.
- Reprodução não aninhada das métricas do script 10 (o docstring registra AUC 0,916 e TSS 0,790 para o ensemble), com comparação impressa contra `ensemble_metricas.csv`.
- Laço externo: as mesmas 4 partições de blocos de 5°. Para cada partição externa, só com as 3 partições de treino: validação cruzada interna em blocos, TSS interno por algoritmo (pesos e regra de exclusão TSS < 0,4), limiar de máximo TSS por algoritmo e para o ensemble nas predições internas fora da amostra, ajuste nas 3 partições e predição da partição externa. Reporta AUC (sem limiar) e TSS, sensibilidade e especificidade no limiar escolhido internamente, além do "otimismo" (não aninhado − aninhado).
- Sensibilidade de hiperparâmetros avaliada nos laços interno e externo: MaxEnt multiplicador 1, 2, 3 e 5; RF `min_samples_leaf` 1 ou 5 × `max_features` "sqrt" ou 0,5; GLM C = 0,1, 1 ou 10; GBM profundidade 3 ou 5 × taxa de aprendizado 0,05 ou 0,1. Registra quantas vezes cada configuração seria escolhida pelo TSS interno e o desempenho externo dessa escolha.
- Paralelização com `joblib` em 4 processos.

**Entradas.** As mesmas do script 10 para o clima atual, e `tabelas/ensemble_metricas.csv` (comparação).

**Saídas.** `tabelas/ensemble_aninhado.csv`, `tabelas/ensemble_aninhado_particoes.csv`, `tabelas/ensemble_hiperparametros.csv`, `tabelas/ensemble_hiperparametros_particoes.csv`, `tabelas/ensemble_hiperparametros_selecao.csv`, `artigo/tab_ensemble_aninhado.tex`.

**Uso.**
```bash
python analise_cuscuta_climex/scripts/19_ensemble_aninhado.py            # aninhado e hiperparâmetros
python analise_cuscuta_climex/scripts/19_ensemble_aninhado.py --sem-hp   # só a avaliação aninhada
```

**No artigo.** Tabela `tab:ensemble_aninhado`.

### `20_equivalencia_climex.py`

**Objetivo.** Testar a equivalência entre o motor Python e saídas do CLIMEX oficial existentes no repositório. Não há saída oficial do CLIMEX para *C. partita*; as duas referências disponíveis são de outras espécies.

**Método.**
- Referência 1: `Bufo marinus Reference.csv` (função "Compare Locations", estações meteorológicas da Austrália, 2005). Parâmetros convertidos do arquivo `Bufo marinus - Cane toad.cxp` por `motor_climex/cxp_to_params.py`; clima lido do banco de estações `CX_Station_Metdata.mm` (Access) com `access_parser`.
- Referência 2 (hipótese): `cu21.csv`, grade CliMond CM10 1975H, comparada aos parâmetros da linha "CU_21" de `data/processed/climex_params/Parameters_Tested.xlsx` (planilha de outra espécie). O docstring registra que a hipótese não se confirmou (DS oficial igual a zero em todas as células; r do EI = 0,18), por isso essa referência fica só no CSV e não entra na tabela do artigo.
- O motor roda com seus padrões (`evap_coef` = 0,8, Smax = 100 mm), não com o coeficiente usado para *Cuscuta*.
- Para cada índice (EI, GI, CS, HS, DS, WS): n, médias, desvio absoluto médio e máximo, correlação de Pearson, porcentagem de valores idênticos após arredondamento para inteiro e porcentagem com desvio ≤ 5. Para o EI: concordância de classe e de EI > 0. Estresses oficiais acima de 100 são truncados em 100.

**Entradas.** Pasta comercial do CLIMEX/DYMEX em `software/Dymex - PPV690/` (não incluída no repositório): `Models/Climex/Bufo marinus Reference.csv`, `Models/Climex/Species/Bufo marinus - Cane toad.cxp`, `Models/Climex/cu21.csv`, `MetData/CX_Station_Metdata.mm`; `data/processed/climex_params/Parameters_Tested.xlsx`; `NPZ10`.

**Saídas.** `tabelas/equivalencia_climex.csv`, `tabelas/equivalencia_climex_pontos.csv` (todos os pontos do Bufo e amostra de até 20.000 células do CM10), `artigo/tab_equivalencia.tex` (só a referência Bufo).

**Uso.**
```bash
python analise_cuscuta_climex/scripts/20_equivalencia_climex.py              # Bufo e CU_21 em CM10
python analise_cuscuta_climex/scripts/20_equivalencia_climex.py --sem-cm10   # só o Bufo
```

**No artigo.** Tabela `tab:equivalencia` (apêndice).

### `21_hospedeiras_cmip6.py`

**Objetivo.** Refazer a análise de hospedeiras do script 09 com as bases do desenho final do artigo: CliMond 30' V3, EI de CU_24, cenários CMIP6 e ensemble final de *C. partita*.

**Método.**
- Grade CliMond CM30 V3 na América do Sul e as mesmas variáveis bioclimáticas do ensemble (`10_ensemble_sdm.escolhe_vars`).
- Três conjuntos de hospedeiras: `diamantina` (a lista original do script 09; saídas sem sufixo), `caatinga` (*Z. diphylla* e hospedeiras citadas em etiquetas de herbário do Nordeste) e `completo` (todas, incluindo 11 hospedeiras de etiquetas de herbário do GBIF registradas em `dados/hospedeiras/hospedeiras_etiquetas_herbario.csv`).
- Registros do GBIF lidos do cache `dados/hospedeiras/` pela função `gbif` do script 09 (que baixa da API se o arquivo da espécie não existir) e limpos com a mesma função `limpa`; uma célula por registro a no máximo 0,35°.
- MaxEnt por hospedeira com pelo menos 15 células, com a função `ajusta` do script 09 (multiplicador 1 a 4 por validação cruzada em blocos de 5°); background alvo-grupo com até 10.000 células (densidade suavizada, piso de 2 %); limiar no 10º percentil das presenças de treino.
- Futuro: a hospedeira é adequada numa célula se passar do limiar em pelo menos 3 dos 5 GCMs (maioria); o EI usa a mediana dos 5 GCMs e o ensemble a média das probabilidades.
- Sobreposição de nicho (D, I) entre cada hospedeira e o ensemble ou o EI de *C. partita*, no atual e em cada SSP.
- Área com EI > 0, EI ≥ 10 e ensemble acima do limiar, com e sem pelo menos uma hospedeira adequada, no consenso e por GCM; hospedeiras adequadas nas células com registro de *C. partita*.

**Entradas.** `NPZ30_V3`, `data/external/climond/cm30_cmip6_<gcm>_<ssp>_2050.npz`, `dados/grades/ei_america_sul_cm30v3_CU24.csv`, `ei_america_sul_cmip6_<gcm>_<ssp>_CU24.csv`, `ensemble_cm30v3.csv`, `ensemble_cmip6_<gcm>_<ssp>.csv`, `tabelas/ensemble_metricas.csv`, `dados/ocorrencias_cuscuta_partita_limpas.csv`, `dados/hospedeiras/*.csv`.

**Saídas.** Para cada conjunto (sufixo vazio, `_caatinga` ou `_completo`): `tabelas/hospedeiras_registros_cmip6<suf>.csv`, `hospedeiras_maxent_cmip6<suf>.csv`, `hospedeiras_sobreposicao_cmip6<suf>.csv`, `hospedeiras_area_ei_cmip6<suf>.csv`, `hospedeiras_area_ei_gcm_cmip6<suf>.csv`, `hospedeiras_ocorrencias_cmip6<suf>.csv`; `figuras/fig_hospedeiras_riqueza_cmip6<suf>_{pt,en}.png` e `fig_hospedeiras_ei_cmip6<suf>_{pt,en}.png`. As saídas não substituem as do script 09.

**Uso.**
```bash
python analise_cuscuta_climex/scripts/21_hospedeiras_cmip6.py                     # os três conjuntos
python analise_cuscuta_climex/scripts/21_hospedeiras_cmip6.py caatinga completo   # conjuntos escolhidos
```

**Tempo aproximado.** Cerca de 10 minutos para os três conjuntos.

**No artigo.** Figura `fig:hospedeiras` (`fig_hospedeiras_ei_cmip6_completo_pt.png`); as tabelas `tab_hospedeiras.tex` e `tab_hosp_areas.tex` do apêndice são montadas a partir dessas tabelas (não são escritas por script).

## Módulos auxiliares

### `climex_lote.py`

Utilitários para rodar o motor CLIMEX em lote, sobre uma grade CliMond inteira, um recorte ou pontos de ocorrência.

- Ao ser importado, acrescenta `motor_climex/` ao `sys.path` e importa `monthly_to_weekly_climate` (de `climate_prep.py`) e `ClimexParams`, `run_climex` (de `climex_engine.py`).
- Constantes de caminho: `ROOT` (raiz do repositório) e os arquivos `.npz` do CliMond (`NPZ10`, `NPZ10_2080`, `NPZ30`, `NPZ30_V3`, `NPZ30_ACCESS1`, `NPZ30_CNRM`; ver tabela no início).
- `KEYS = ("EI", "GIa", "TI", "MI", "CS", "HS", "DS", "WS")`: ordem das colunas devolvidas pelo motor.
- `load_grid(npz)`: lê lat, lon, tmin, tmax e chuva do `.npz` (com cache LRU de até 4 grades).
- `run_idx(params, npz, idx, workers=None)`: roda o motor nas células `idx` em paralelo (`multiprocessing` com contexto `fork`); cada célula converte as normais mensais em clima semanal e devolve os 8 índices de `KEYS`. TI e MI semanais são resumidos pela média anual × 100; células com erro devolvem NaN.
- `bbox_idx(npz, bbox)`: índices das células dentro de um retângulo (lon mín., lat mín., lon máx., lat máx.).
- `nearest_idx(npz, lats, lons)`: célula mais próxima de cada ponto (árvore KD).
- `clean(params)`: converte da convenção do CLIMEX (THCS, DHCS, THCSA e HDS negativas) para a do motor (valores absolutos) e descarta chaves que `ClimexParams` não conhece.

### `estilo_mapas.py`

Estilo gráfico das figuras finais do artigo (projeção plate carrée, contornos Natural Earth), usado pelos scripts 12, 13, 14, 16, 18 e 21.

- Paleta: cores de oceano, terra, bordas e texto; `EI_COLORS`, `EI_CMAP` e `EI_NORM` para as quatro classes de EI, com rótulos em português e inglês (`EI_CLASSES`); `PROB_CMAP` (probabilidade), `STRESS_CMAP` (estresses), `AGREE_COLORS` (concordância) e `CHANGE_COLORS` (mudança entre períodos).
- `setup()`: parâmetros do matplotlib (fonte Inter ou DejaVu Sans, tamanhos, 300 dpi, `bbox_inches="tight"`).
- `classify(ei)`: classes 0 a 3 de EI (limites 0, 10 e 20).
- `raster(lat, lon, val, bbox, step)`: converte valores por célula em matriz alinhada aos centros das células e devolve a extensão para `imshow`.
- `base(ax, bbox, grid_step)`: fundo do mapa (oceano, terra, limites, grade de meridianos e paralelos com rótulos em graus N/S/E/W); devolve o contorno de terra.
- `overlay(ax, land_path, img, ext, states, bbox, **kw)`: desenha o raster recortado pela terra, com contornos de países e, opcionalmente, dos estados do Brasil.
- `ei_map(...)`: combina `base`, `classify`, `raster` e `overlay` para um mapa de classes de EI.
- `ei_handles(lang)`, `panel_letter(ax, letter)`: elementos de legenda e letra do painel.
- `class_bar(ax, ei, area, lang)`: barra horizontal fina abaixo do mapa com a proporção de área de cada classe de EI.
- `cell_area(lat, step)`: área da célula em km², (111,32 × passo)² × cos(latitude).
