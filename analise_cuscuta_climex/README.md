# Guia de resultados: *Cuscuta partita* na América do Sul (CLIMEX + ensemble correlativo)

Projeto da disciplina de Modelagem de Distribuição de Espécies (UFVJM, orientador
Prof. Ricardo Siqueira da Silva). A espécie foi modelada com o CLIMEX
(reimplementação em Python do modelo mecanicista) e com um ensemble correlativo
(MaxEnt, Random Forest, GLM e GBM). O projeto inclui cenários futuros do CMIP6
(2041 a 2060) e uma análise das plantas hospedeiras.

Este guia serve para avaliar os resultados. Ele indica onde está cada tabela e cada
figura, qual script a gera e se ela entra no artigo. Os números citados foram lidos
dos arquivos em `tabelas/`.

## 1. Dois conjuntos de resultados

A pasta guarda dois conjuntos de resultados. Eles coexistem, mas não devem ser
misturados:

| | Versão da disciplina | Desenho final do artigo |
|---|---|---|
| Rodada CLIMEX | CU_23 (coef. de evapotranspiração 0,5) | CU_24 (= CU_23 com coef. de evapotranspiração 0,4) |
| Clima atual | CliMond 10' (América do Sul) e 30' (mundo), normais 1961 a 1990 | CliMond 30' V3, linha de base 1981 a 2010 |
| Clima futuro | 2080, CSIRO-Mk3.0, SRES A2 (um único GCM, como em Silva et al. 2017) | CMIP6, 2041 a 2060, 5 GCMs (ACCESS-CM2, EC-Earth3-Veg, IPSL-CM6A-LR, MIROC6, MPI-ESM1-2-HR) × SSP2-4.5 e SSP5-8.5 |
| Ocorrências | 128 (120 de calibração no Brasil e 8 de validação fora do Brasil) | 136 (125 de calibração e 11 de validação), após a inclusão de `dados/ocorrencias_suplementares.csv` |
| Scripts | 02 a 09 | 10 a 21 (06 e 17 já usam CU_24; 08b usa CU_24 com CMIP5 RCP 8.5) |
| Figuras típicas | `fig1_ei_mundial`, `fig2_ei_america_do_sul`, `fig3_validacao`, `fig4_estresses_america_do_sul`, `fig7` a `fig12` | `fig1_ei_global`, `fig2_ei_sa_scenarios`, `fig3_stresses_sa`, `fig4_gcm_agreement`, `fig_*` |

A versão da disciplina segue o formato da atividade: tabela de parâmetros, mapas de
EI, validação regional e um cenário futuro. O desenho final é o do manuscrito
(`artigo/main.tex`). Ele acrescenta o ensemble, a comparação justa entre os modelos,
os cenários do CMIP6, testes de robustez e as hospedeiras.

**Classes do Índice Ecoclimático (EI)**, as mesmas de Silva et al. (2017):
inadequado (EI = 0), marginal (0 < EI < 10), adequado (10 ≤ EI < 20) e
ótimo (EI ≥ 20).

## 2. Principais resultados (desenho final, CU_24)

### 2.1 CLIMEX no clima atual

- **Calibração** (`sintese_rodadas.csv`): na CU_24, 125 de 125 ocorrências de
  calibração têm EI > 0 (92,0% com EI ≥ 20; EI mediano de 40,2). Na validação, 10 de 11
  têm EI > 0. A área com EI > 0 cobre 60,1% da América do Sul (11,25 milhões de km²).
  A CU_23, nessa mesma linha de base, recuperava 119 das 125.
- **Área por classe** (`area_classes_cmip6.csv`, clima atual): inadequado 7,48 milhões
  de km² (39,9%), marginal 1,30 (6,9%), adequado 2,90 (15,5%) e ótimo 7,05 (37,6%).
- **Sensibilidade** (`sensibilidade_parametros.csv`): os parâmetros mais sensíveis
  são DV2 (−10,5% na área ótima com −2 °C), DV0 (até 8,1%), HWS (6,9%), SMWS (5,1%) e o
  coeficiente de evapotranspiração (4,8% com ±10%). Nenhuma perturbação levou uma
  ocorrência a EI = 0.

### 2.2 Ensemble correlativo

- **Validação cruzada em blocos espaciais de 5°, 4 partições**
  (`ensemble_metricas.csv`): ensemble com AUC 0,916 ± 0,044, TSS 0,790 ± 0,055,
  sensibilidade 0,987 e especificidade 0,803, limiar de máximo TSS 0,048. Por algoritmo:
  MaxEnt com AUC 0,907 e TSS 0,758; RF com 0,911 e 0,803; GLM com 0,880 e 0,721; GBM com
  0,856 e 0,696.
- **Avaliação aninhada** (`ensemble_aninhado.csv`): quando limiar e pesos são escolhidos
  só nas partições de treino, a AUC do ensemble fica em 0,916, mas o TSS cai de 0,790
  para 0,562 ± 0,309 (otimismo de 0,229). Entre os algoritmos, o otimismo do TSS vai de
  0,117 (MaxEnt) a 0,278 (GBM).
- **Importância das variáveis** (`ensemble_variaveis.csv`, ΔAUC médio entre os quatro
  algoritmos): BIO12 (0,197), BIO1 (0,115), BIO4 (0,108), BIO2 (0,063), BIO15 (0,024) e
  BIO18 (0,019).
- **Área acima do limiar** (`ensemble_area_cmip6.csv`): 15,1% da área de estudo no clima
  atual.

### 2.3 Comparação CLIMEX × ensemble

- **Avaliação que não premia a superprevisão** (`avaliacao_comparativa.csv`; 73 células
  de calibração e 10 de validação). Na validação independente, o CLIMEX tem sensibilidade
  0,9 no limiar EI > 0, mas prevê 60,1% da área; nesse conjunto, AUC_área = 0,679 e
  Boyce = 0,321. O ensemble tem sensibilidade 0,4 com 15,1% da área, AUC_área = 0,807 e
  Boyce = 0,841. Na calibração, a AUC_área é 0,837 no CLIMEX e 0,994 no ensemble.
- **Incerteza por bootstrap** (`bootstrap_validacao.csv`; 2.000 reamostragens das 10
  células). Diferença ensemble − CLIMEX: AUC_área +0,128 (IC 95% de 0,018 a 0,228;
  98,6% das reamostragens > 0), Boyce +0,52 (de 0,111 a 0,880) e TSS máximo +0,106
  (de −0,001 a 0,284).
- **Jackknife por célula** (`validacao_loo.csv`): ao retirar cada uma das 10 células de
  validação, a vantagem do ensemble em AUC_área fica entre +0,104 e +0,169, e em Boyce
  entre +0,32 e +0,56. A sensibilidade do ensemble continua menor que a do CLIMEX em
  todos os casos (diferença de −0,44 a −0,56). O ponto de Bogotá (1937, sem localidade)
  é o único com EI = 0.
- **Correlação de Spearman** entre EI e probabilidade (`correlacao_climex_ensemble.csv`):
  ρ = 0,699 na área de estudo (6.514 células), 0,590 nas células com EI > 0 e −0,029 nas
  ocorrências de calibração (p = 0,81).
- **Sobreposição e concordância no clima atual** (`overlap_climex_ensemble.csv`,
  `agreement_climex_ensemble.csv`): D de Schoener = 0,458 e I de Warren = 0,755.
  2,61 milhões de km² são adequados para os dois modelos, 8,65 milhões só para o
  CLIMEX, 0,22 milhão só para o ensemble e 7,26 milhões para nenhum.
  Observação: pela área em km², a concordância é de 52,7%, valor citado no artigo. A
  coluna `agreement_pct` dos CSVs traz 54,6% (atual), 55,4% (SSP2-4.5) e 57,2%
  (SSP5-8.5), e não coincide com a razão das áreas. Convém conferir o denominador.

### 2.4 Cenários futuros (CMIP6, 2041 a 2060)

- **CLIMEX, consenso dos 5 GCMs pela mediana do EI** (`area_classes_cmip6.csv`):

  | Classe | Atual | SSP2-4.5 | SSP5-8.5 |
  |---|---|---|---|
  | Inadequado | 39,9% | 36,5% | 34,2% |
  | Marginal | 6,9% | 12,5% | 13,8% |
  | Adequado | 15,5% | 16,9% | 18,2% |
  | Ótimo | 37,6% | 34,1% | 33,9% |

  A área com EI > 0 aumenta, mas a classe ótima diminui. Entre os GCMs, a área inadequada
  varia de 36,0% a 37,4% (SSP2-4.5) e de 34,1% a 35,7% (SSP5-8.5).
- **CLIMEX nas ocorrências** (`ei_ocorrencias_cmip6.csv`): em 99,0% (SSP2-4.5) e 99,4%
  (SSP5-8.5) das combinações de ocorrência de calibração e GCM, o EI segue > 0. Nas
  ocorrências de validação, todas seguem com EI > 0.
- **Ensemble** (`ensemble_area_cmip6.csv`): a área acima do limiar passa de 15,1% para
  20,1% (SSP2-4.5; 16,4% a 23,4% entre GCMs) e 24,5% (SSP5-8.5; 18,1% a 28,5%).
- **Concordância futura** (`overlap_agreement_cmip6.csv`): D = 0,506 e I = 0,780
  (SSP2-4.5); D = 0,523 e I = 0,786 (SSP5-8.5). A área "ambos adequados" sobe para 3,50 e
  4,32 milhões de km².
- **Extrapolação (MESS)** (`mess_cmip6.csv`): a área com MESS < 0 em pelo menos 3 dos 5 GCMs
  é de 6,7% (SSP2-4.5) e 18,9% (SSP5-8.5). Por GCM, vai de 1,6% (MPI-ESM1-2-HR, SSP2-4.5) a
  41,4% (ACCESS-CM2, SSP5-8.5). BIO1 é a variável mais dissimilar em todos os GCMs.
  Até 51,4% da área futura adequada do ensemble (ACCESS-CM2, SSP5-8.5) cai em clima
  sem análogo.

### 2.5 Equivalência do motor Python

Não há saída do CLIMEX oficial para *C. partita*. Com o sapo *Bufo marinus* (227
estações na Austrália; `equivalencia_climex.csv`), o EI do motor Python tem r = 0,96
com o oficial, desvio absoluto médio de 2,14, a mesma classe em 85,0% das estações e
concordância de EI > 0 em 94,3%. O estresse de seca diverge (r = 0,52) por causa da
evapotranspiração aproximada. A comparação com `cu21.csv` (r = 0,18 no EI) parte de
uma atribuição de parâmetros hipotética e não deve ser usada como evidência.

### 2.6 Hospedeiras (CU_24, CMIP6)

Redução da área com EI ≥ 10 quando se exige ao menos uma hospedeira com clima
adequado na célula (`hospedeiras_area_ei_cmip6*.csv`):

| Lista de hospedeiras | Espécies modeladas | Atual | SSP2-4.5 | SSP5-8.5 | Ocorrências com hospedeira adequada |
|---|---|---|---|---|---|
| `diamantina` (sem sufixo) | 6 | 12,0% | 26,9% | 32,7% | 63,2% de 136 |
| `caatinga` | 9 | 1,4% | 6,3% | 9,2% | 100% |
| `completo` (artigo) | 17 | 0,6% | 3,2% | 5,7% | 100% |

Na lista completa, a redução por GCM vai de 1,8% a 11,6% (SSP2-4.5) e de 3,0% a 10,5%
(SSP5-8.5) (`hospedeiras_area_ei_gcm_cmip6_completo.csv`). Assim, a restrição por
hospedeira depende mais da lista usada do que do clima. O AUC em blocos dos MaxEnt das
hospedeiras vai de 0,708 (*Zornia diphylla*) a 0,955 (*Calliandra depauperata*)
(`hospedeiras_maxent_cmip6_completo.csv`).

### 2.7 Versão da disciplina (CU_23), para referência

- 120 de 120 ocorrências de calibração com EI > 0 (IC 95% de Wilson de 0,969 a 1,000) e
  7 de 8 de validação (0,875). O erro é Bogotá. AUC com fundo aleatório = 0,743, Boyce
  contínuo = 0,362 e TSS máximo = 0,415 (`metricas_validacao.csv`).
- Os 5 pontos de coleta no PE do Biribiri (990 a 1.200 m) têm EI de 24,7 a 30,6 e
  estresse de frio nulo (`ei_pontos_PEBI.csv`).
- Em 2080 (A2), na América do Sul, a classe ótima perde 41,3% da área e a marginal
  cresce 252% (`area_classes_2080.csv`).
- Exigir hospedeira reduz a área com EI ≥ 10 em 8,6% no clima atual e em 30,7% em 2080
  (`area_ei_com_hospedeira.csv`).

## 3. Tabelas (`tabelas/`)

### Dados

| Arquivo | Conteúdo (colunas principais) | Script |
|---|---|---|
| `ei_por_ocorrencia.csv` | EI, GIa, CS, HS, DS, WS e classe de EI em cada uma das 128 ocorrências (versão da disciplina, CU_23); `pais`, `conjunto`, `locality`, `source`, `year` | 04_tabelas.py |
| `CLIMEX_parameter_Cuscuta_partita.xlsx` | Tabela 1 da atividade: parâmetros finais com referência e justificativa, dados fisiológicos da literatura, validação ponto a ponto e referências (ABNT) | 04_tabelas.py |

### Calibração CLIMEX

| Arquivo | Conteúdo (colunas principais) | Script |
|---|---|---|
| `rodadas_calibracao.csv` | Rodadas CU_1 a CU_23 (CliMond 1961 a 1990): todos os parâmetros, `cal_EI>0`, `cal_EI>=10`, `cal_EI>=20`, `val_EI>0`, `area_EI>0_AS`, `area_EI>=20_AS` | 02_calibracao.py |
| `Parameters_Tested_Cuscuta_partita.xlsx` | Mesmas rodadas no layout da planilha modelo, com a rodada final destacada | 04_tabelas.py |
| `sintese_rodadas.csv` | CU_1 a CU_24 recalculadas na linha de base 1981 a 2010: `rodada_base`, `mudancas`, `cal_n_EI_pos`, `cal_pct_EI_ge20`, `cal_EI_mediana`, `val_n_EI_pos`, `area_Mkm2_EI_pos`, custo marginal em área por ocorrência recuperada (fonte das tabelas de síntese do artigo e do suplemento) | 17_sintese_rodadas.py |

### Sensibilidade

| Arquivo | Conteúdo (colunas principais) | Script |
|---|---|---|
| `sensibilidade_parametros.csv` | Um parâmetro por vez em torno da CU_24: `parametro`, `passo`, `area_ei0_Mkm2`, `area_ei20_Mkm2`, `d_area_ei0_pct`, `d_area_ei20_pct`, `r2`, ocorrências por classe e perdidas (fonte da tabela de sensibilidade do artigo) | 06_sensibilidade.py |

### Validação

| Arquivo | Conteúdo (colunas principais) | Script |
|---|---|---|
| `metricas_validacao.csv` | CU_23: sensibilidade com IC de Wilson, AUC e TSS (fundo aleatório e alvo-grupo), Boyce contínuo, sensibilidade − prevalência por limiar (`grupo`, `metrica`, `valor`, `obs`) | 07_validacao_metricas.py |
| `ei_pontos_PEBI.csv` | EI, GIa, TI, MI e estresses nos 5 pontos de coleta do PE do Biribiri (CU_23, 10') | 07_validacao_metricas.py |
| `validacao_loo.csv` | Jackknife das 10 células de validação: célula removida, `auc_area_*`, `boyce_*`, `sens_*`, `tss_max_*` dos dois modelos e diferenças `dif_*` (tabela do artigo) | 18_validacao_loo.py |
| `bootstrap_validacao.csv` | Bootstrap (2.000 reamostragens) de AUC_área, Boyce e TSS máximo: valor e IC 95% de cada modelo, diferença e `prop_dif_maior_0` (tabela do artigo) | 16_mess_bootstrap.py |

### Ensemble

| Arquivo | Conteúdo (colunas principais) | Script |
|---|---|---|
| `ensemble_metricas.csv` | `algorithm`, `mean_auc`, `mean_tss`, sensibilidade, especificidade, `threshold` (validação cruzada em blocos; tabela do artigo) | 10_ensemble_sdm.py |
| `ensemble_variaveis.csv` | Importância por permutação: `algorithm`, `variable`, `base_auc`, `permuted_auc`, `delta_auc` | 10_ensemble_sdm.py |
| `ensemble_area_classes.csv` | Área acima do limiar e probabilidade média, por algoritmo, no clima atual e no CMIP5 RCP 8.5 (ACCESS1-0, CNRM-CM5) | 10_ensemble_sdm.py |
| `ensemble_aninhado.csv` | Métricas não aninhadas × aninhadas por algoritmo: `auc_aninhado`, `tss_aninhado`, limiar e peso internos, `otimismo_tss` (fonte da tabela do artigo) | 19_ensemble_aninhado.py |
| `ensemble_aninhado_particoes.csv` | O mesmo por partição externa: `n_pres_teste`, `auc`, `tss`, `limiar_interno`, `peso_interno` | 19_ensemble_aninhado.py |
| `ensemble_hiperparametros.csv` | Configurações de hiperparâmetros testadas: `config`, `padrao`, TSS e AUC internos e externos, vezes escolhida | 19_ensemble_aninhado.py |
| `ensemble_hiperparametros_particoes.csv` | O mesmo por partição externa | 19_ensemble_aninhado.py |
| `ensemble_hiperparametros_selecao.csv` | TSS e AUC externos quando o hiperparâmetro é escolhido no laço interno | 19_ensemble_aninhado.py |

### Comparação CLIMEX × ensemble

| Arquivo | Conteúdo (colunas principais) | Script |
|---|---|---|
| `avaliacao_comparativa.csv` | Por modelo e conjunto: `area_predita_pct`, `sens_limiar_proprio`, `auc_area`, `boyce`, `tss_max`, sensibilidade a 5% a 60% da área (tabela do artigo) | 14_avaliacao_comparativa.py |
| `correlacao_climex_ensemble.csv` | Spearman EI × probabilidade: `recorte`, `n`, `rho`, `p` | 14_avaliacao_comparativa.py |
| `overlap_climex_ensemble.csv` | D de Schoener e I de Warren no clima atual e no CMIP5 (ACCESS1-0, CNRM-CM5); a linha do clima atual vai para a tabela do artigo | 11_comparacao.py |
| `agreement_climex_ensemble.csv` | km² em "ambos adequados", "só CLIMEX", "só ensemble" e "ambos inadequados", e `agreement_pct`, no clima atual e no CMIP5 | 11_comparacao.py |

### Cenários futuros

| Arquivo | Conteúdo (colunas principais) | Script |
|---|---|---|
| `area_classes_cmip6.csv` | Área (km² e %) por classe de EI, CU_24: atual, cada GCM × SSP e consenso pela mediana (tabela do artigo) | 15_cenarios_cmip6.py |
| `ensemble_area_cmip6.csv` | % da área acima do limiar do ensemble por GCM × SSP e no consenso (média) | 15_cenarios_cmip6.py |
| `overlap_agreement_cmip6.csv` | D, I e áreas de concordância CLIMEX × ensemble no consenso SSP2-4.5 e SSP5-8.5 (tabelas do artigo) | 15_cenarios_cmip6.py |
| `ei_ocorrencias_cmip6.csv` | EI em cada ocorrência por SSP e GCM (`ssp`, `gcm`, `conjunto`, `lat`, `lon`, `EI`) | 15_cenarios_cmip6.py |
| `area_classes_rcp85.csv` | Área por classe de EI, CU_24, no clima atual e no CMIP5 RCP 8.5 2040 a 2059 (ACCESS1-0, CNRM-CM5); análise anterior ao CMIP6 | 08b_cenario_futuro_rcp85.py |
| `ei_ocorrencias_rcp85.csv` | EI, GIa, TI, MI e estresses nas ocorrências, no CMIP5 RCP 8.5 | 08b_cenario_futuro_rcp85.py |
| `area_classes_2080.csv` | Versão da disciplina: área por classe, atual × 2080 A2, para América do Sul, Brasil, regiões e países (`variacao_pct`) | 08_cenario_futuro.py |
| `ei_ocorrencias_2080.csv` | Versão da disciplina: EI, GIa e estresses atuais e de 2080 em cada ocorrência, `delta_EI`, `limitante_2080` | 08_cenario_futuro.py |
| `area_classes_continentes.csv` | Versão da disciplina (CU_23, mundo 30'): área por classe por continente | 05_estatisticas.py |
| `area_classes_paises_top15.csv` | Idem, para os 15 países com maior área adequada | 05_estatisticas.py |
| `area_classes_brasil_regioes.csv` | Idem, por região do Brasil (10') | 05_estatisticas.py |

### Robustez

| Arquivo | Conteúdo (colunas principais) | Script |
|---|---|---|
| `mess_cmip6.csv` | Por SSP × GCM: `pct_area_mess_neg`, `pct_ens_suit_mess_neg`, `var_mais_dissimilar`; linha "≥3 de 5 GCMs" | 16_mess_bootstrap.py |
| `equivalencia_climex.csv` | Motor Python × CLIMEX oficial (*Bufo marinus*; CU_21 como hipótese): `mae`, `dif_max`, `r_pearson`, `pct_mesma_classe`, `pct_concord_EI0` (fonte da tabela suplementar) | 20_equivalencia_climex.py |
| `equivalencia_climex_pontos.csv` | Valores ponto a ponto (oficial e `_py`) de EI, GI, CS, DS, HS e WS | 20_equivalencia_climex.py |

### Hospedeiras

Nos arquivos do script 21, o sufixo indica a lista de hospedeiras: sem sufixo =
`diamantina`, `_caatinga` e `_completo` (a lista usada no artigo).

| Arquivo | Conteúdo (colunas principais) | Script |
|---|---|---|
| `hospedeiras_registros.csv` | Versão da disciplina: registros GBIF por espécie (`n_gbif_bruto`, `n_limpo`, `n_celulas_10min`) | 09_hospedeiras_maxent.py |
| `maxent_desempenho.csv` | Versão da disciplina: MaxEnt de *C. partita* e das hospedeiras (`beta_multiplier`, `auc_cv_blocos`, área atual e em 2080) | 09_hospedeiras_maxent.py |
| `maxent_variaveis.txt` | Variáveis bioclimáticas usadas no script 09 (BIO1, BIO12, BIO4, BIO15, BIO2, BIO18; correlação absoluta < 0,7) | 09_hospedeiras_maxent.py |
| `sobreposicao_nicho.csv` | Versão da disciplina: D e I entre *C. partita* e cada hospedeira, atual e 2080 | 09_hospedeiras_maxent.py |
| `area_ei_com_hospedeira.csv` | Versão da disciplina: área com EI ≥ 10 com e sem hospedeira, atual e 2080 | 09_hospedeiras_maxent.py |
| `hospedeiras_registros_cmip6.csv` | Lista `diamantina`: registros por espécie (`n_celulas_30min`, `observacao`) | 21_hospedeiras_cmip6.py |
| `hospedeiras_registros_cmip6_caatinga.csv` | Idem, lista `caatinga` | 21_hospedeiras_cmip6.py |
| `hospedeiras_registros_cmip6_completo.csv` | Idem, lista `completo` | 21_hospedeiras_cmip6.py |
| `hospedeiras_maxent_cmip6.csv` | Lista `diamantina`: MaxEnt por hospedeira (`auc_cv_blocos`, `limiar_p10`, área atual, SSP2-4.5 e SSP5-8.5) | 21_hospedeiras_cmip6.py |
| `hospedeiras_maxent_cmip6_caatinga.csv` | Idem, lista `caatinga` | 21_hospedeiras_cmip6.py |
| `hospedeiras_maxent_cmip6_completo.csv` | Idem, lista `completo` (fonte da tabela suplementar de hospedeiras) | 21_hospedeiras_cmip6.py |
| `hospedeiras_sobreposicao_cmip6.csv` | Lista `diamantina`: D e I de cada hospedeira com o ensemble e com o EI, atual e futuros | 21_hospedeiras_cmip6.py |
| `hospedeiras_sobreposicao_cmip6_caatinga.csv` | Idem, lista `caatinga` | 21_hospedeiras_cmip6.py |
| `hospedeiras_sobreposicao_cmip6_completo.csv` | Idem, lista `completo` | 21_hospedeiras_cmip6.py |
| `hospedeiras_area_ei_cmip6.csv` | Lista `diamantina`: área com EI > 0, EI ≥ 10 e acima do limiar do ensemble, com e sem hospedeira, e `reducao_*_pct` (atual e consenso) | 21_hospedeiras_cmip6.py |
| `hospedeiras_area_ei_cmip6_caatinga.csv` | Idem, lista `caatinga` | 21_hospedeiras_cmip6.py |
| `hospedeiras_area_ei_cmip6_completo.csv` | Idem, lista `completo` (fonte da tabela suplementar de áreas) | 21_hospedeiras_cmip6.py |
| `hospedeiras_area_ei_gcm_cmip6.csv` | Lista `diamantina`: o mesmo por GCM × SSP | 21_hospedeiras_cmip6.py |
| `hospedeiras_area_ei_gcm_cmip6_caatinga.csv` | Idem, lista `caatinga` | 21_hospedeiras_cmip6.py |
| `hospedeiras_area_ei_gcm_cmip6_completo.csv` | Idem, lista `completo` | 21_hospedeiras_cmip6.py |
| `hospedeiras_ocorrencias_cmip6.csv` | Lista `diamantina`: em cada ocorrência de *C. partita*, `EI_atual`, `n_hosp_atual` e adequação de cada hospedeira | 21_hospedeiras_cmip6.py |
| `hospedeiras_ocorrencias_cmip6_caatinga.csv` | Idem, lista `caatinga` | 21_hospedeiras_cmip6.py |
| `hospedeiras_ocorrencias_cmip6_completo.csv` | Idem, lista `completo` | 21_hospedeiras_cmip6.py |

## 4. Figuras (`figuras/`)

O sufixo `_en` indica a versão em inglês. Os arquivos `*_rascunho.png` (rascunhos do
script 06) e a pasta `_estilo_antigo/` não fazem parte da entrega.

### Versão da disciplina (CU_23, clima 1961 a 1990)

| Figura (pt / en) | O que mostra | Script | No artigo? |
|---|---|---|---|
| `fig1_ei_mundial.png` | EI mundial (CliMond 30') com as ocorrências de calibração e validação | 03_mapas.py | Não |
| `fig2_ei_america_do_sul.png` | EI na América do Sul (CliMond 10') com as ocorrências | 03_mapas.py | Não |
| `fig3_validacao.png` | EI na região de validação (norte da América do Sul e Caribe) | 03_mapas.py | Não |
| `fig4_estresses_america_do_sul.png` | Estresses de frio, calor, seca e umidade (100 = letal) | 03_mapas.py | Não |
| `fig7_boyce_limiares.png` | Índice de Boyce contínuo e curva de limiares de EI | 07_validacao_metricas.py | Não |
| `fig8_ei_2080.png` | EI atual × 2080 (CSIRO-Mk3.0, A2) | 08_cenario_futuro.py | Não |
| `fig9_mudanca_classes_2080.png` | Ganho e perda de classe, ΔEI e fator limitante em 2080 | 08_cenario_futuro.py | Não |
| `fig10_climex_vs_maxent.png` | CLIMEX × MaxEnt de *C. partita* | 09_hospedeiras_maxent.py | Não |
| `fig11_riqueza_hospedeiras.png` | Riqueza de hospedeiras previstas (atual e 2080) | 09_hospedeiras_maxent.py | Não |
| `fig12_ei_com_hospedeira.png` | EI ≥ 10 com e sem hospedeira adequada | 09_hospedeiras_maxent.py | Não |

### Desenho final do artigo (CU_24, CliMond V3, CMIP6)

| Figura (pt / en) | O que mostra | Script | No artigo? |
|---|---|---|---|
| `graphical_abstract_en.jpg` | Resumo gráfico (só em inglês) | montado à parte, sem script | Sim, resumo gráfico |
| `fig1_ei_global.png` / `fig1_ei_global_en.png` | EI global no clima atual (1981 a 2010), com as ocorrências | 12_figuras_artigo.py | Figura do artigo |
| `fig2_ei_sa_scenarios.png` / `fig2_ei_sa_scenarios_en.png` | EI na América do Sul: atual, SSP2-4.5 e SSP5-8.5 (mediana dos 5 GCMs), com barras de área por classe | 12_figuras_artigo.py | Figura do artigo |
| `fig3_stresses_sa.png` / `fig3_stresses_sa_en.png` | Estresses CS, HS, DS e WS no clima atual | 12_figuras_artigo.py | Figura do artigo |
| `fig4_gcm_agreement.png` / `fig4_gcm_agreement_en.png` | Mudança na área com EI > 0 e concordância entre os 5 GCMs (SSP2-4.5 e SSP5-8.5) | 12_figuras_artigo.py | Figura do artigo |
| `fig5_sensibilidade.png` / `fig5_sensibilidade_en.png` | Tornado da sensibilidade: variação da área com EI > 0 e EI ≥ 20 | 13_figuras_complementares.py (a partir da tabela do 06) | Figura do artigo |
| `fig6_sensibilidade_mapas.png` / `fig6_sensibilidade_mapas_en.png` | ΔEI espacial para DV2, DV0 e HWS nas perturbações extremas | 13_figuras_complementares.py (cache do 06) | Figura do artigo |
| `fig_ensemble_algorithms.png` / `fig_ensemble_algorithms_en.png` | Probabilidade atual por MaxEnt, RF, GLM, GBM e ensemble | 12_figuras_artigo.py (versão antiga no 10) | Figura do artigo |
| `fig_ensemble_importancia.png` / `fig_ensemble_importancia_en.png` | Importância das variáveis por permutação (ΔAUC) | 13_figuras_complementares.py | Figura do artigo |
| `fig_ensemble_futuro.png` / `fig_ensemble_futuro_en.png` | Probabilidade do ensemble: atual, SSP2-4.5 e SSP5-8.5 (média dos 5 GCMs), com o contorno do limiar | 13_figuras_complementares.py | Figura do artigo |
| `fig_comparison_current.png` / `fig_comparison_current_en.png` | CLIMEX (classes de EI) × ensemble (probabilidade) no clima atual | 12_figuras_artigo.py (versão antiga no 11) | Figura do artigo |
| `fig_agreement_all_scenarios.png` / `fig_agreement_all_scenarios_en.png` | Concordância espacial CLIMEX × ensemble: atual, SSP2-4.5 e SSP5-8.5 | 12_figuras_artigo.py (versão antiga no 11) | Figura do artigo |
| `fig_validacao_regiao.png` / `fig_validacao_regiao_en.png` | Validação independente no norte da América do Sul e Caribe: EI e probabilidade | 13_figuras_complementares.py | Figura do artigo |
| `fig_curvas_omissao.png` / `fig_curvas_omissao_en.png` | Sensibilidade × proporção da área predita (calibração e validação) | 14_avaliacao_comparativa.py | Figura do artigo |
| `fig_scatter_ei_vs_ensemble.png` / `fig_scatter_ei_vs_ensemble_en.png` | EI × probabilidade do ensemble nas ocorrências | 12_figuras_artigo.py (versão antiga no 11) | Figura do artigo |
| `fig_mess_cmip6.png` / `fig_mess_cmip6_en.png` | Número de GCMs com MESS < 0 (clima sem análogo) em SSP2-4.5 e SSP5-8.5 | 16_mess_bootstrap.py | Figura do artigo |
| `fig_hospedeiras_ei_cmip6_completo_pt.png` / `fig_hospedeiras_ei_cmip6_completo_en.png` | EI ≥ 10 com e sem hospedeira adequada (lista completa): atual, SSP2-4.5 e SSP5-8.5 | 21_hospedeiras_cmip6.py | Material suplementar |
| `fig_hospedeiras_ei_cmip6_pt.png` / `fig_hospedeiras_ei_cmip6_en.png` | Idem, lista `diamantina` | 21_hospedeiras_cmip6.py | Não |
| `fig_hospedeiras_ei_cmip6_caatinga_pt.png` / `fig_hospedeiras_ei_cmip6_caatinga_en.png` | Idem, lista `caatinga` | 21_hospedeiras_cmip6.py | Não |
| `fig_hospedeiras_riqueza_cmip6_pt.png` / `fig_hospedeiras_riqueza_cmip6_en.png` | Riqueza de hospedeiras previstas (lista `diamantina`): atual e futuros | 21_hospedeiras_cmip6.py | Não |
| `fig_hospedeiras_riqueza_cmip6_caatinga_pt.png` / `fig_hospedeiras_riqueza_cmip6_caatinga_en.png` | Idem, lista `caatinga` | 21_hospedeiras_cmip6.py | Não |
| `fig_hospedeiras_riqueza_cmip6_completo_pt.png` / `fig_hospedeiras_riqueza_cmip6_completo_en.png` | Idem, lista `completo` | 21_hospedeiras_cmip6.py | Não |

### Etapas intermediárias (CU_24 com CMIP5 RCP 8.5, antes do CMIP6)

| Figura | O que mostra | Script | No artigo? |
|---|---|---|---|
| `fig_climex_future_rcp85.png` | EI atual × ACCESS1-0 e CNRM-CM5 (RCP 8.5, 2040 a 2059) | 08b_cenario_futuro_rcp85.py | Não |
| `fig_climex_agreement.png` | Concordância entre os dois GCMs do CMIP5 (CLIMEX) | 08b_cenario_futuro_rcp85.py | Não |
| `fig_ensemble_current.png` | Probabilidade atual do ensemble (estilo antigo) | 10_ensemble_sdm.py | Não |
| `fig_ensemble_future.png` | Ensemble no CMIP5 RCP 8.5 (ACCESS1-0, CNRM-CM5) | 10_ensemble_sdm.py | Não |
| `fig_ensemble_importance.png` | Importância das variáveis (estilo antigo, inglês) | 10_ensemble_sdm.py | Não |
| `fig_agreement_current.png` | Concordância CLIMEX × ensemble no clima atual (estilo antigo) | 11_comparacao.py | Não |

Os scripts 10 e 11 também gravam versões antigas de `fig_ensemble_algorithms`,
`fig_comparison_current`, `fig_agreement_all_scenarios` e `fig_scatter_ei_vs_ensemble`.
Por isso o script 12 deve rodar depois deles.

## 5. Dados (`dados/`)

| Arquivo ou pasta | Conteúdo |
|---|---|
| `ocorrencias_cuscuta_partita_limpas.csv` | 136 ocorrências limpas (`pais`, `conjunto`, `lat`, `lon`, `locality`, `source`, `year`, `coord_uncertainty_km`, `georef_method`, `record_ref`); gerado pelo 01_ocorrencias.py |
| `ocorrencias_calibracao.csv`, `ocorrencias_validacao.csv` | Coordenadas de calibração (125, Brasil) e de validação (11: Colômbia, Venezuela, Curaçao e Bolívia) |
| `ocorrencias_suplementares.csv` | 25 registros acrescentados (speciesLink, GBIF recente), com incerteza ≤ 30 km |
| `_versao_anterior_128/` | Conjunto anterior de 128 ocorrências (120 + 8), usado na versão da disciplina |
| `pontos_coleta_PEBI.csv` | 5 pontos de coleta própria no PE do Biribiri (Diamantina, MG), com altitude |
| `rodadas.json` | Parâmetros CLIMEX de CU_1 a CU_24 (gerado pelo 02_calibracao.py); `evap_coef` = 0,5 na CU_23 e 0,4 na CU_24 |
| `hospedeiras/<Gênero_espécie>.csv` e `.json` | Cache dos registros GBIF de 20 hospedeiras (baixado pelo 09, reutilizado pelo 21) |
| `hospedeiras/hospedeiras_etiquetas_herbario.csv` | 14 registros de exsicatas de *C. partita* cuja etiqueta cita a hospedeira (`hospedeira`, `herbario`, `catalogo`, `texto_etiqueta`) |

### Grades (`dados/grades/`)

As grades são CSVs com uma linha por célula (`lat`, `lon` e índices). Padrões de nome:

| Padrão | Conteúdo |
|---|---|
| `ei_mundo_cm30_final.csv`, `ei_america_sul_cm10_final.csv` | CU_23 no clima 1961 a 1990 (mundo 30' e América do Sul 10'); colunas EI, GIa, TI, MI, CS, HS, DS, WS (03_mapas.py) |
| `ei_america_sul_cm10_2080_final.csv` | CU_23 em 2080 A2 (08_cenario_futuro.py) |
| `ei_mundo_cm30v3_CU24.csv`, `ei_america_sul_cm30v3_CU24.csv` | CU_24 no clima 1981 a 2010 (mundo e América do Sul); são a base dos scripts 06 e 11 a 21. A grade da América do Sul é gravada pelo script 08b; a mundial foi gerada com a função `rodar` de `03_mapas.py` (CU_24, `NPZ30_V3`) |
| `ei_america_sul_cmip6_<GCM>_<ssp>_CU24.csv` | CU_24 por GCM e SSP, 2041 a 2060 (15_cenarios_cmip6.py) |
| `ei_america_sul_cmip6_<ssp>_consenso_CU24.csv` | Consenso: `EI_mediana` e `n_gcm_EI_pos` (número de GCMs com EI > 0) |
| `ensemble_cm30v3.csv` | Probabilidade atual do ensemble e de cada algoritmo (10_ensemble_sdm.py) |
| `ensemble_cmip6_<GCM>_<ssp>.csv`, `ensemble_cmip6_<ssp>_consenso.csv` | Ensemble no CMIP6; o consenso tem `prob_media` e `n_gcm_acima_limiar` (15_cenarios_cmip6.py) |
| `ei_america_sul_{access1,cnrm}_rcp85_CU24.csv`, `ensemble_{access1,cnrm}_rcp85.csv` | Etapa CMIP5 RCP 8.5 (2040 a 2059), lidas pelo 11_comparacao.py |
| `ei_cm30v3_{current,ACCESS1-0,CNRM-CM5}.csv` | Cache do 08b_cenario_futuro_rcp85.py |
| `sensibilidade_ei_cm30v3_amostra.npz` | Cache dos EI perturbados da análise de sensibilidade da CU_24 (06, lido pelo 13) |
| `sensibilidade_ei_amostra.npz`, `_sensibilidade_ei_cm30v3_amostra_occ128.npz` | Caches antigos de sensibilidade (versão CU_23 e conjunto de 128 ocorrências) |

## 6. Limitações

1. **Motor CLIMEX em Python.** Os EI vêm da reimplementação aberta em Python (skill
   `climex-model`), não do software oficial. Ela segue as equações do manual v4, mas a
   evapotranspiração é aproximada (Hargreaves). Por isso o coeficiente de
   evapotranspiração foi reduzido do padrão 0,8 para 0,5 na CU_23 e para **0,4 na CU_24**
   (`dados/rodadas.json`; docstring do `17_sintese_rodadas.py`). Na linha de base 1981 a
   2010, a CU_23 deixava 6 ocorrências do semiárido com EI = 0, e a CU_24 recupera as
   125. A justificativa está no manual (sec. 5.3.3: o coeficiente diminui com menor área
   foliar; *Cuscuta* é áfila). Mesmo assim, os valores de umidade do solo não são
   diretamente comparáveis aos de estudos feitos no CLIMEX oficial. O teste com *Bufo
   marinus* confirma boa equivalência no EI (r = 0,96), mas não no estresse de seca
   (r = 0,52).
2. **Correção no motor.** Uma versão anterior dividia o índice anual de estresse por 52.
   O manual (sec. 5.4, p. 42) diz que o estresse acumulado de 1,0 corresponde ao índice
   100. Mapas antigos em `data/maps/climex/` foram feitos antes da correção.
3. **Poucos pontos de validação.** São 11 registros em 10 células, muitos deles de
   herbário antigo (1845 a 1981). O jackknife e o bootstrap mostram que a vantagem do
   ensemble em AUC_área e Boyce se mantém, mas os intervalos são largos. O índice de
   Boyce com 9 ou 10 presenças é instável.
4. **Bogotá.** O registro de 1937, sem localidade (cerca de 2.600 m), é o único com
   EI = 0. A coordenada provavelmente aponta para o herbário, não para o local de coleta.
5. **Temperaturas cardeais.** Vêm da germinação de uma congênere (*C. campestris*), pois
   não há ensaio publicado para *C. partita*. DV2 e DV0 estão entre os parâmetros mais
   sensíveis.
6. **Desempenho do ensemble.** O TSS de 0,790 é otimista. Na avaliação aninhada ele cai
   para 0,562. A AUC não muda.
7. **Futuro.** O clima do CMIP6 foi aplicado por fatores de mudança (WorldClim) sobre a
   base CliMond, e a umidade relativa ficou fixa na linha de base. Em SSP5-8.5, até
   18,9% da área tem clima sem análogo em pelo menos 3 GCMs, o que exige cautela com o
   ensemble nessas regiões.
8. **Hospedeiras.** A restrição por hospedeira depende fortemente da lista usada (redução
   de 0,6% a 12,0% no clima atual). Os registros do GBIF têm viés de amostragem, e
   algumas hospedeiras têm poucas células (por exemplo, *Calliandra fasciculata*, com 26).

## 7. Reproduzir

```bash
PY=.claude/skills/climex-model/.venv/bin/python3
# Versão da disciplina (CU_23)
$PY analise_cuscuta_climex/scripts/01_ocorrencias.py
$PY analise_cuscuta_climex/scripts/02_calibracao.py          # ~5 min
$PY analise_cuscuta_climex/scripts/03_mapas.py CU_23 --sufixo final
$PY analise_cuscuta_climex/scripts/04_tabelas.py
$PY analise_cuscuta_climex/scripts/05_estatisticas.py
$PY analise_cuscuta_climex/scripts/07_validacao_metricas.py
$PY analise_cuscuta_climex/scripts/08_cenario_futuro.py
$PY analise_cuscuta_climex/scripts/09_hospedeiras_maxent.py  # baixa o GBIF na 1ª vez
# Desenho final do artigo (CU_24)
$PY analise_cuscuta_climex/scripts/06_sensibilidade.py
$PY analise_cuscuta_climex/scripts/08b_cenario_futuro_rcp85.py
$PY analise_cuscuta_climex/scripts/10_ensemble_sdm.py
$PY analise_cuscuta_climex/scripts/11_comparacao.py
$PY analise_cuscuta_climex/scripts/15_cenarios_cmip6.py
$PY analise_cuscuta_climex/scripts/12_figuras_artigo.py && $PY analise_cuscuta_climex/scripts/12_figuras_artigo.py --lang en
$PY analise_cuscuta_climex/scripts/13_figuras_complementares.py && $PY analise_cuscuta_climex/scripts/13_figuras_complementares.py --lang en
$PY analise_cuscuta_climex/scripts/14_avaliacao_comparativa.py
$PY analise_cuscuta_climex/scripts/16_mess_bootstrap.py
$PY analise_cuscuta_climex/scripts/17_sintese_rodadas.py
$PY analise_cuscuta_climex/scripts/18_validacao_loo.py
$PY analise_cuscuta_climex/scripts/19_ensemble_aninhado.py
$PY analise_cuscuta_climex/scripts/20_equivalencia_climex.py
$PY analise_cuscuta_climex/scripts/21_hospedeiras_cmip6.py   # três listas; requer 09, 10 e 15
```

Referências de método dos scripts 06 a 09: `referencias_aprofundamento.md`.
