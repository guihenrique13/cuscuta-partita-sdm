# Modelagem CLIMEX de *Cuscuta partita*

Entregas da atividade (tabela de parâmetros, mapas de EI e validação regional),
seguindo o formato de Silva et al. (2017), o artigo usado como modelo.

## Arquivos

| Arquivo | Conteúdo |
|---|---|
| `tabelas/CLIMEX_parameter_Cuscuta_partita.xlsx` | **Tabela 1**: parâmetros finais com referência e justificativa; dados fisiológicos da literatura; validação ponto a ponto; lista de referências (ABNT) |
| `tabelas/Parameters_Tested_Cuscuta_partita.xlsx` | Todas as rodadas testadas (CU_1 a CU_23) no layout da planilha modelo, com colunas de resultado; a rodada final está destacada |
| `tabelas/rodadas_calibracao.csv` | Mesmas rodadas em CSV |
| `tabelas/ei_por_ocorrencia.csv` | EI, GI e estresses em cada ocorrência (modelo final) |
| `figuras/fig1_ei_mundial.png` | EI mundial (CliMond 30') |
| `figuras/fig2_ei_america_do_sul.png` | EI na América do Sul (CliMond 10') com ocorrências |
| `figuras/fig3_validacao.png` | Região de validação: norte da América do Sul e Caribe |
| `figuras/fig4_estresses_america_do_sul.png` | Estresses de frio, calor, seca e úmido |
| `scripts/01..04_*.py` | Pipeline reproduzível (ocorrências → calibração → mapas → tabelas) |

## Aprofundamento (scripts 06–09)

| Arquivo | Conteúdo |
|---|---|
| `scripts/06_sensibilidade.py` | Sensibilidade dos parâmetros, um por vez (Taylor & Kumar 2012), em amostra de 1/4 da grade da América do Sul (`--completo` usa a grade toda) |
| `tabelas/sensibilidade_parametros.csv`, `figuras/fig5_sensibilidade.png`, `fig6_sensibilidade_mapas.png` | Variação de área por parâmetro (tornado) e mapas de ΔEI para DV2, DV0 e SMWS |
| `scripts/07_validacao_metricas.py` | Sensibilidade com IC de Wilson, AUC/TSS (fundo aleatório e alvo-grupo), Boyce contínuo, curva de limiares; EI nos pontos de coleta do PEBI |
| `tabelas/metricas_validacao.csv`, `ei_pontos_PEBI.csv`, `figuras/fig7_boyce_limiares.png` | Resultados das métricas |
| `scripts/08_cenario_futuro.py` | CU_23 no clima 2080 (CliMond CSIRO-Mk3.0, SRES A2, 10') |
| `figuras/fig8_ei_2080.png`, `fig9_mudanca_classes_2080.png`, `tabelas/area_classes_2080.csv`, `ei_ocorrencias_2080.csv` | EI atual × 2080, ganho/perda de classe, fator limitante |
| `scripts/09_hospedeiras_maxent.py` | Hospedeiras (GBIF) + MaxEnt (elapid) para *C. partita* e 7 hospedeiras; sobreposição de nicho (D, I); EI restrito à presença de hospedeira |
| `tabelas/hospedeiras_registros.csv`, `maxent_desempenho.csv`, `sobreposicao_nicho.csv`, `area_ei_com_hospedeira.csv`, `figuras/fig10..12_*.png` | Resultados do eixo hospedeira |
| `referencias_aprofundamento.md` | Referências de método para os scripts 06–09 |

## Legendas sugeridas

**Figura 1.** Índice Ecoclimático (EI) de *Cuscuta partita* no mundo, modelado com CLIMEX para o clima atual (CliMond, 1961–1990, 30'). Inadequado (EI = 0), marginal (0 < EI < 10), adequado (10 ≤ EI < 20) e ótimo (EI ≥ 20). Círculos: ocorrências usadas na calibração (Brasil); triângulos: ocorrências reservadas para a validação.

**Figura 2.** EI de *C. partita* na América do Sul (CliMond 10') com as ocorrências conhecidas.

**Figura 3.** Validação do modelo: EI no norte da América do Sul e no Caribe (Colômbia, Venezuela e Curaçao), região cujas ocorrências não foram usadas no ajuste dos parâmetros.

**Figura 4.** Índices anuais de estresse de frio (CS), calor (HS), seca (DS) e umidade (WS) na América do Sul; 100 = letal.

## Método resumido

- **Ocorrências** (GBIF, iDigBio, iNaturalist, coleta própria): só coordenadas originais, sem duplicatas; lat/lon invertidos corrigidos (Parnamirim-PE); registros com localidade igual ao nome do país descartados. Resultado: 120 pontos de calibração (Brasil) e 8 de validação (fora do Brasil).
- **Região de validação**: norte da América do Sul e Caribe. Assim como Silva et al. (2017) reservaram a região andina, esses pontos ficaram fora da calibração.
- **Temperaturas cardeais**: germinação de *C. campestris* (não há ensaio publicado para *C. partita*). **Umidade e estresses**: ajustados por tentativa e erro contra as ocorrências (manual do CLIMEX, sec. 6.1).
- **Resultado**: 100% das ocorrências de calibração com EI > 0 (83% ótimas); 7 de 8 de validação com EI > 0 (87,5%). O único erro é Bogotá (4,65°N, 74,1°W, ~2.600 m, registro de 1937, sem localidade). A coordenada provavelmente aponta para o herbário, não para o local da coleta; o modelo dá estresse de frio letal ali.

## Limitações (declarar no trabalho)

1. Os EI vêm da **reimplementação aberta em Python** do CLIMEX (skill `climex-model`), não do software oficial. Ela segue as equações do manual v4, mas a evapotranspiração é aproximada (Hargreaves). Por isso o **coeficiente de evapotranspiração foi reduzido para 0,5**: com 0,8 o solo nunca umedece na Caatinga mais seca (< 700 mm/ano). O ajuste se justifica pelo manual (sec. 5.3.3: "reduz com menor área foliar"; *Cuscuta* é áfila), mas os valores de SM não são diretamente comparáveis aos de estudos feitos no CLIMEX oficial.
2. **Correção no motor**: a versão anterior dividia o índice anual de estresse por 52. O manual (sec. 5.4, p. 42) diz que estresse acumulado de 1,0 corresponde a índice 100. Mapas antigos em `data/maps/climex/` foram feitos antes da correção.
3. São poucos pontos de validação (n = 8) e muitos registros antigos de herbário.
4. As temperaturas cardeais vêm de uma espécie congênere (*C. campestris*). A distribuição da hospedeira não foi modelada.

## Reproduzir

```bash
PY=.claude/skills/climex-model/.venv/bin/python3
$PY analise_cuscuta_climex/scripts/01_ocorrencias.py
$PY analise_cuscuta_climex/scripts/02_calibracao.py        # todas as rodadas (~5 min)
$PY analise_cuscuta_climex/scripts/03_mapas.py CU_23 --sufixo final
$PY analise_cuscuta_climex/scripts/04_tabelas.py
$PY analise_cuscuta_climex/scripts/06_sensibilidade.py      # ~9 min em 4 núcleos
$PY analise_cuscuta_climex/scripts/07_validacao_metricas.py
$PY analise_cuscuta_climex/scripts/08_cenario_futuro.py     # ~75 s
$PY analise_cuscuta_climex/scripts/09_hospedeiras_maxent.py # ~13 min; baixa GBIF na 1ª vez (requer elapid, scikit-learn, requests)
```
