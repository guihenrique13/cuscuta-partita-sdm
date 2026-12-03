# Adequabilidade climática de *Cuscuta partita* na América do Sul: CLIMEX × ensemble correlativo

Código, dados de ocorrência e resultados do trabalho da disciplina de Modelagem
(PPG em Produção Vegetal, UFVJM), que deu origem ao manuscrito:

> Carneiro, G. H. F.; Silva, R. S. *Comparação e complementaridade de modelos
> mecanicista e correlativo de distribuição de espécies na estimativa da
> adequabilidade climática atual e futura da holoparasita* Cuscuta partita
> *na América do Sul.* UFVJM. Manuscrito em preparação.

<p align="center">
  <img src="analise_cuscuta_climex/figuras/graphical_abstract_en.jpg" alt="Resumo gráfico do estudo" width="850">
</p>

## Sumário

1. [O que o projeto faz](#o-que-o-projeto-faz)
2. [Principais resultados](#principais-resultados)
   - [Galeria de figuras](#galeria-de-figuras)
3. [Estrutura do repositório](#estrutura-do-repositório)
4. [Fluxo da análise](#fluxo-da-análise)
5. [O que cada script faz](#o-que-cada-script-faz)
6. [Como reproduzir](#como-reproduzir)
7. [Dados não incluídos](#dados-não-incluídos)
8. [Limitações conhecidas](#limitações-conhecidas)

Documentação detalhada:

- [`analise_cuscuta_climex/scripts/README.md`](analise_cuscuta_climex/scripts/README.md): cada script da análise (método, entradas, saídas, uso).
- [`analise_cuscuta_climex/README.md`](analise_cuscuta_climex/README.md): guia de resultados (cada tabela e figura, e o script que a gera).
- [`motor_climex/README.md`](motor_climex/README.md): equações e arquivos do motor CLIMEX em Python.
- [`coleta_ocorrencias/README.md`](coleta_ocorrencias/README.md): download e consolidação das ocorrências.

## O que o projeto faz

*Cuscuta partita* é uma holoparasita generalista da Caatinga, do Cerrado e dos
campos rupestres. Não existe modelo bioclimático mecanicista publicado para
nenhuma espécie do gênero. O projeto:

1. **Coleta e limpa as ocorrências** (GBIF, iDigBio, iNaturalist, speciesLink e
   coletas próprias): 136 registros, 125 de calibração no Brasil e 11 de
   validação independente (Colômbia, Venezuela, Curaçao e Bolívia).
2. **Ajusta um modelo mecanicista CLIMEX** por tentativa e erro (24 rodadas,
   `CU_1` a `CU_24`). O CLIMEX foi reimplementado em Python a partir das
   equações do manual da versão 4 (pasta `motor_climex/`).
3. **Ajusta um ensemble correlativo** (MaxEnt, Random Forest, GLM e Gradient
   Boosting, ponderados pelo TSS) com validação cruzada em blocos espaciais de 5°.
4. **Compara os dois modelos** com métricas que não premiam quem prediz mais
   área (curva de omissão por área, índice de Boyce, TSS, correlação de Spearman).
5. **Projeta os dois para 2041–2060** (CMIP6, SSP2-4.5 e SSP5-8.5, cinco GCMs),
   com MESS para mostrar onde o clima futuro não tem análogo no presente.
6. **Testa a robustez**: sensibilidade dos parâmetros, validação aninhada do
   ensemble, *jackknife* e *bootstrap* da validação independente, e
   equivalência do motor Python com uma saída do CLIMEX oficial.
7. **Cruza com as hospedeiras**: MaxEnt das plantas hospedeiras documentadas e
   EI restrito às áreas com pelo menos uma hospedeira adequada.

## Principais resultados

| Métrica | CLIMEX (`CU_24`) | Ensemble |
|---|---|---|
| Área da América do Sul predita como adequada (atual) | 60,1 % (EI > 0) | 15,1 % (acima do limiar) |
| Validação cruzada em blocos | não se aplica | AUC 0,92; TSS 0,79 (0,56 na avaliação aninhada) |
| Registros independentes reconhecidos (n = 11) | 10 | 4 |
| AUC por área nos registros independentes | 0,68 | 0,81 |
| Índice de Boyce contínuo | 0,32 | 0,84 |
| Área adequada 2041–2060, SSP2-4.5 / SSP5-8.5 | 63,5 % / 65,8 % | 20,1 % / 24,5 % |

- O CLIMEX acerta mais registros porque prediz muito mais área. Com a mesma
  proporção de área, o ensemble ordena melhor os registros independentes.
- Os dois concordam no gradiente continental (Spearman ρ = 0,70), mas não na
  ordenação dentro das células com ocorrência (ρ ≈ 0).
- No futuro, os ganhos de área ficam na margem sul e na borda norte da
  Amazônia; as perdas não passam de 0,5 % da área. Entre 7 % e 19 % da área terá
  clima sem análogo no presente (MESS < 0), onde o ensemble extrapola.

As tabelas de origem desses números estão em `analise_cuscuta_climex/tabelas/`
(veja o [guia de resultados](analise_cuscuta_climex/README.md)).

### Galeria de figuras

Figuras do artigo, geradas pelos scripts (versões em inglês com sufixo `_en` na mesma pasta).

#### CLIMEX: Índice Ecoclimático no clima atual e em 2041–2060

<img src="analise_cuscuta_climex/figuras/fig2_ei_sa_scenarios.png" alt="CLIMEX: Índice Ecoclimático no clima atual e em 2041–2060" width="100%">

EI da rodada final `CU_24` na América do Sul: (a) clima atual (CliMond 1981–2010); (b) SSP2-4.5 e (c) SSP5-8.5, consenso de cinco GCMs do CMIP6. A barra abaixo de cada mapa mostra a proporção da área em cada classe. Círculos: 125 ocorrências de calibração; triângulos: 11 de validação independente. Script `12_figuras_artigo.py`.

#### CLIMEX × ensemble no clima atual

<img src="analise_cuscuta_climex/figuras/fig_comparison_current.png" alt="CLIMEX × ensemble no clima atual" width="100%">

(a) Classes de EI do CLIMEX; (b) probabilidade do ensemble ponderado por TSS, com o contorno do limiar de máximo TSS (0,048). O CLIMEX funciona como envelope amplo (60 % da área com EI > 0); o ensemble concentra a adequabilidade no Nordeste, no Cerrado e no norte da Venezuela (15 % da área). Script `12_figuras_artigo.py`.

#### Comparação justa: sensibilidade por proporção de área predita

<img src="analise_cuscuta_climex/figuras/fig_curvas_omissao.png" alt="Comparação justa: sensibilidade por proporção de área predita" width="100%">

Sensibilidade dos dois modelos em função da fração da área de estudo predita como adequada, nos registros de calibração (a) e de validação independente (b). Com a mesma área, o ensemble recupera mais registros (AUC<sub>área</sub> 0,81 contra 0,68 na validação). Os pontos marcam o limiar adotado em cada modelo. Script `14_avaliacao_comparativa.py`.

#### Ensemble: adequabilidade atual e futura

<img src="analise_cuscuta_climex/figuras/fig_ensemble_futuro.png" alt="Ensemble: adequabilidade atual e futura" width="100%">

Probabilidade do ensemble no clima atual (a) e em 2041–2060 sob SSP2-4.5 (b) e SSP5-8.5 (c), média de cinco GCMs. A área acima do limiar passa de 15,1 % para 20,1 % e 24,5 %. Script `13_figuras_complementares.py`.

#### Adequabilidade climática com presença de hospedeiras

<img src="analise_cuscuta_climex/figuras/fig_hospedeiras_ei_cmip6_completo_pt.png" alt="Adequabilidade climática com presença de hospedeiras" width="100%">

Células com EI ≥ 10 em que pelo menos uma hospedeira documentada é climaticamente adequada (MaxEnt), no clima atual e em 2041–2060. Exigir a hospedeira reduz pouco a área adequada (−0,6 % a −5,7 %), porque a guilda de hospedeiras é ampla. Script `21_hospedeiras_cmip6.py`.

#### Outras figuras

<table>
  <tr>
    <td align="center" width="50%"><img src="analise_cuscuta_climex/figuras/fig1_ei_global.png" alt="EI global (CLIMEX)" width="100%"><br><sub>EI global (CLIMEX)</sub></td>
    <td align="center" width="50%"><img src="analise_cuscuta_climex/figuras/fig3_stresses_sa.png" alt="Estresses de frio, calor, seca e umidade" width="100%"><br><sub>Estresses de frio, calor, seca e umidade</sub></td>
  </tr>
  <tr>
    <td align="center" width="50%"><img src="analise_cuscuta_climex/figuras/fig5_sensibilidade.png" alt="Sensibilidade dos parâmetros" width="100%"><br><sub>Sensibilidade dos parâmetros</sub></td>
    <td align="center" width="50%"><img src="analise_cuscuta_climex/figuras/fig_ensemble_algorithms.png" alt="Algoritmos do ensemble" width="100%"><br><sub>Algoritmos do ensemble</sub></td>
  </tr>
  <tr>
    <td align="center" width="50%"><img src="analise_cuscuta_climex/figuras/fig4_gcm_agreement.png" alt="Concordância entre GCMs (CLIMEX)" width="100%"><br><sub>Concordância entre GCMs (CLIMEX)</sub></td>
    <td align="center" width="50%"><img src="analise_cuscuta_climex/figuras/fig_mess_cmip6.png" alt="Clima sem análogo (MESS)" width="100%"><br><sub>Clima sem análogo (MESS)</sub></td>
  </tr>
</table>

Todas as figuras e o script que gera cada uma estão no [guia de resultados](analise_cuscuta_climex/README.md).

## Estrutura do repositório

```
.
├── README.md                     este arquivo
├── requirements.txt              dependências Python com as versões usadas
├── coleta_ocorrencias/           etapa 0: download das ocorrências por API (scripts 00–08)
├── motor_climex/                 motor CLIMEX em Python (índices de crescimento, estresses, EI)
├── analise_cuscuta_climex/
│   ├── README.md                 guia de resultados: cada tabela e figura, e de onde vem
│   ├── scripts/                  pipeline de análise (scripts 01–21) + módulos auxiliares
│   │   └── README.md             documentação detalhada de cada script
│   ├── dados/                    ocorrências limpas, rodadas de calibração, hospedeiras
│   │   └── grades/               saídas em grade 0,5° (EI e probabilidades, atual e futuros)
│   ├── tabelas/                  resultados numéricos (CSV e XLSX)
│   └── figuras/                  figuras (PNG; sufixo _en = versão em inglês)
└── data/
    ├── external/                 dados brutos das fontes (GBIF, iDigBio, iNaturalist, speciesLink, Natural Earth)
    └── processed/                base consolidada de Cuscuta e planilhas de parâmetros do orientador
```

## Fluxo da análise

```mermaid
flowchart TD
    A[coleta_ocorrencias 00-08<br>APIs GBIF, iDigBio, iNaturalist, EPPO, GenBank] --> B[data/processed/<br>cuscuta_dados_geral_regularizado.csv]
    B --> C[01 limpeza<br>calibração x validação]
    C --> D[02 calibração CLIMEX<br>rodadas CU_1..CU_24]
    D --> E[03 mapas de EI<br>04 tabelas de parâmetros]
    D --> F[06 sensibilidade<br>17 síntese das rodadas<br>20 equivalência do motor]
    C --> G[10 ensemble<br>MaxEnt + RF + GLM + GBM]
    G --> H[19 validação aninhada]
    E --> I[15 cenários CMIP6<br>CLIMEX e ensemble]
    G --> I
    E --> J[11 comparação<br>14 avaliação por área]
    G --> J
    J --> K[16 MESS + bootstrap<br>18 jackknife]
    I --> K
    I --> L[21 hospedeiras CMIP6]
    I --> M[12, 13 figuras do artigo]
    J --> M
```

## O que cada script faz

Resumo. A documentação completa (entradas, saídas, opções, tempo de execução)
está em [`analise_cuscuta_climex/scripts/README.md`](analise_cuscuta_climex/scripts/README.md).

### Etapa 0: coleta de ocorrências (`coleta_ocorrencias/`)

| Script | O que faz |
|---|---|
| `00_country_centroids.py` | Centróide de cada país (Natural Earth), usado quando falta coordenada |
| `01_gbif_partita.py` | Baixa os registros de *C. partita* do GBIF |
| `02_gbif_congeneres.py` | Baixa os registros das congêneres (grupo-alvo do *background*) |
| `03_idigbio.py`, `04_inaturalist.py` | Registros do iDigBio e observações do iNaturalist |
| `05_eppo_status.py` | Status regulatório na EPPO (precisa da chave `EPPO_API_KEY`) |
| `06_genbank_vouchers.py` | Vouchers e coletores dos acessos do GenBank |
| `07_merge_master_csv.py` | Junta todas as fontes em um CSV com a coluna `source` |
| `08_regularize_coordinates.py` | Georreferencia registros sem coordenada (Nominatim ou centróide) |

### Etapas 1 a 21: análise (`analise_cuscuta_climex/scripts/`)

| Script | Bloco | O que faz |
|---|---|---|
| `01_ocorrencias.py` | Dados | Limpa as ocorrências e separa calibração (Brasil) e validação (fora do Brasil) |
| `02_calibracao.py` | CLIMEX | Roda todas as rodadas de parâmetros e mede acerto e área de cada uma |
| `03_mapas.py` | CLIMEX | Mapas de EI (mundo e América do Sul) e de estresses para uma rodada |
| `04_tabelas.py` | CLIMEX | Planilhas de parâmetros no formato da disciplina |
| `05_estatisticas.py` | CLIMEX | Área por classe de EI por continente, país e região do Brasil |
| `06_sensibilidade.py` | CLIMEX | Sensibilidade dos parâmetros, um por vez (Taylor & Kumar 2012) |
| `07_validacao_metricas.py` | CLIMEX | Sensibilidade com IC, AUC/TSS, Boyce e curva de limiares |
| `08_cenario_futuro.py` | CLIMEX | Cenário 2080 (CSIRO-Mk3.0, A2), versão da disciplina |
| `08b_cenario_futuro_rcp85.py` | CLIMEX | Cenário RCP 8.5 2040–2059 (CMIP5, 2 GCMs) |
| `09_hospedeiras_maxent.py` | Hospedeiras | MaxEnt das hospedeiras e sobreposição de nicho, versão da disciplina |
| `10_ensemble_sdm.py` | Ensemble | Ajusta MaxEnt, RF, GLM e GBM com validação em blocos e monta o ensemble |
| `11_comparacao.py` | Comparação | Sobreposição (D, I) e mapas de concordância CLIMEX × ensemble |
| `12_figuras_artigo.py` | Figuras | Mapas principais do artigo (`--lang en` para inglês) |
| `13_figuras_complementares.py` | Figuras | Sensibilidade, validação e ensemble no estilo do artigo |
| `14_avaliacao_comparativa.py` | Comparação | Comparação justa: curvas de omissão por área, Boyce, TSS, Spearman |
| `15_cenarios_cmip6.py` | Futuro | CMIP6 2041–2060 (5 GCMs × 2 SSPs) pelo método delta, CLIMEX e ensemble |
| `16_mess_bootstrap.py` | Robustez | MESS do clima futuro e *bootstrap* da validação independente |
| `17_sintese_rodadas.py` | Robustez | O que cada rodada de calibração mudou e quanto custou em área |
| `18_validacao_loo.py` | Robustez | *Jackknife* (retira uma célula de validação por vez) |
| `19_ensemble_aninhado.py` | Robustez | Validação cruzada aninhada do ensemble e sensibilidade de hiperparâmetros |
| `20_equivalencia_climex.py` | Robustez | Compara o motor Python com uma saída do CLIMEX oficial (*Bufo marinus*) |
| `21_hospedeiras_cmip6.py` | Hospedeiras | Hospedeiras no desenho final (CU_24, CMIP6), com três listas de hospedeiras |
| `climex_lote.py` | Módulo | Roda o motor CLIMEX na grade CliMond ou em pontos |
| `estilo_mapas.py` | Módulo | Estilo comum dos mapas (projeção, contornos, cores) |

Os scripts 05, 07, 08 e 09 são a **versão da disciplina** (rodada `CU_23`,
CliMond 10' 1961–1990, cenário 2080 A2). O artigo usa o **desenho final**
(`CU_24`, CliMond 30' 1981–2010, CMIP6), produzido pelos scripts 10 a 21. Os
dois conjuntos de resultados foram mantidos e usam nomes de arquivo diferentes.

## Como reproduzir

### 1. Ambiente

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### 2. Dados climáticos

Ficam fora do repositório (ver [Dados não incluídos](#dados-não-incluídos)).
Converter o CliMond para `.npz` com `motor_climex/climond_export.py` e salvar
em `data/external/climond/`. O script 15 baixa o WorldClim sozinho.

### 3. Ordem de execução

Os caminhos são resolvidos a partir da localização de cada script, então eles
podem ser chamados de qualquer pasta. Na raiz do repositório:

```bash
S=analise_cuscuta_climex/scripts

# Etapa 0 (opcional: os resultados já estão em data/)
for f in coleta_ocorrencias/0*.py; do python "$f"; done

# Ocorrências e CLIMEX
python $S/01_ocorrencias.py
python $S/02_calibracao.py
python $S/03_mapas.py CU_24
python $S/04_tabelas.py
python $S/06_sensibilidade.py                 # ~9 min em 4 núcleos

# Ensemble, cenários e comparação
python $S/10_ensemble_sdm.py
python $S/11_comparacao.py
python $S/15_cenarios_cmip6.py                # baixa o WorldClim na 1ª vez
python $S/14_avaliacao_comparativa.py
python $S/16_mess_bootstrap.py

# Robustez
python $S/17_sintese_rodadas.py
python $S/18_validacao_loo.py
python $S/19_ensemble_aninhado.py
python $S/20_equivalencia_climex.py           # precisa da pasta do CLIMEX/DYMEX
python $S/21_hospedeiras_cmip6.py             # ~10 min

# Figuras (por último: sobrescrevem versões antigas geradas pelos scripts 10 e 11)
python $S/12_figuras_artigo.py && python $S/12_figuras_artigo.py --lang en
python $S/13_figuras_complementares.py && python $S/13_figuras_complementares.py --lang en
```

Versão da disciplina (opcional): `05_estatisticas.py`, `07_validacao_metricas.py`,
`08_cenario_futuro.py`, `08b_cenario_futuro_rcp85.py` e `09_hospedeiras_maxent.py`.

## Dados não incluídos

Ficam fora do repositório por tamanho ou licença:

- **CliMond** (Kriticos et al. 2012): CM30 1981–2010 V3 e CM10 1961–1990,
  <https://www.climond.org>. Exportar com `motor_climex/climond_export.py`
  para `data/external/climond/cm30_2000h_v3.npz` (e `cm10_1975h.npz`,
  `cm10_2080_a2.npz` para a versão da disciplina).
- **WorldClim 2.1** (Fick & Hijmans 2017): baixado pelo script 15 em
  `data/external/worldclim_cmip6/`.
- **CLIMEX/DYMEX** (software comercial): só o script 20 usa, para ler a saída
  oficial de referência de *Bufo marinus*.
- Manuscrito, relatório e PDFs de referência.

Os registros de ocorrência mantêm as licenças das bases de origem (GBIF,
iDigBio, iNaturalist, speciesLink); ao reutilizá-los, cite as fontes.

## Limitações conhecidas

1. O CLIMEX usado é uma **reimplementação em Python**, não o software oficial.
   Segue as equações do manual v4, mas a evapotranspiração é aproximada
   (Hargreaves). Comparado com a saída oficial de *Bufo marinus* (script 20),
   não há equivalência numérica exata nos índices de umidade.
2. As temperaturas cardeais vêm de uma congênere (*C. campestris*); não há
   ensaio publicado para *C. partita*.
3. A validação independente tem só 11 registros (10 células); por isso os
   scripts 16 e 18 medem a incerteza dessas métricas.
4. A umidade relativa futura é mantida igual à atual (o WorldClim não a fornece).

## Contato

Guilherme Henrique Fernandes Carneiro (PPG em Produção Vegetal, UFVJM)
Ricardo Siqueira da Silva (orientador, UFVJM)
